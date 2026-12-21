"""真实 BLAST+ 与文件输出管理的验收测试。"""
import csv
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import engine

BLAST = all(shutil.which(name) for name in ("makeblastdb", "blastn", "blastdbcmd"))


class SplitTests(unittest.TestCase):
    def test_multi_record_coordinates_and_tail(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            ref = root / "reference.fa"
            ref.write_text(">a\nACGTACGT\n>b\nAAAAAA\n>short\nAC\n")
            state, task = engine.submit(dict(kind="split", input=str(ref), output=str(root),
                                            name="chunks", window=4, step=3))
            self.assertEqual(engine.execute(state, task), 0)
            output = list(engine.fasta_records(root / "chunks.fasta"))
            self.assertEqual([s for _, s in output], ["ACGT", "TACG", "AAAA"])
            self.assertIn("_4_7", output[1][0])
            self.assertEqual({p.name for p in root.iterdir() if p.is_file()}, {"reference.fa", "chunks.fasta"})
            self.assertEqual(len(list((root / ".targetworkbench").iterdir())), 1)

    def test_invalid_parameters_names_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            ref = root / "ref.fasta"
            ref.write_text(">r\nACGT\n")
            base = dict(kind="split", input=str(ref), output=str(root), name="result", window=4, step=1)
            with self.assertRaises(ValueError):
                engine.submit(dict(base, step=5))
            with self.assertRaises(ValueError):
                engine.submit(dict(base, name="../bad"))
            state, task = engine.submit(base)
            with self.assertRaisesRegex(ValueError, "正在使用"):
                engine.submit(base)
            self.assertEqual(engine.execute(state, task), 0)
            with self.assertRaisesRegex(ValueError, "已存在"):
                engine.submit(base)

    def test_failures_release_output_reservation_and_remove_temp_files(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            ref = root / "short.fa"
            ref.write_text(">r\nACGT\n")
            config = dict(kind="split", input=str(ref), output=str(root), name="empty", window=500, step=100)
            state, task = engine.submit(config)
            self.assertEqual(engine.execute(state, task), 1)
            self.assertEqual(engine.load_job(state, task)["status"], "failed")
            self.assertFalse((root / "empty.fasta").exists())
            self.assertEqual(len(list((root / ".targetworkbench").iterdir())), 1)
            # 改成合理窗口，原输出名可以重新提交。
            state, task = engine.submit(dict(config, window=4, step=1))
            self.assertEqual(engine.execute(state, task), 0)


@unittest.skipUnless(BLAST, "需要真实 BLAST+")
class ToolTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="simple_tools_")
        self.root = Path(self.temp.name)
        import random
        rng = random.Random(20261118)
        self.a, self.b, self.c, self.other = ["".join(rng.choice("ACGT") for _ in range(500)) for _ in range(4)]
        self.targets = self.root / "genomes"
        self.targets.mkdir()
        for i, seq in enumerate((self.a+self.b+self.c, self.a+self.b+self.c, self.a+self.b+self.other), 1):
            content = f">same\n{seq}\n"
            if i == 1:
                content += f">dup\n{self.a}\n"
            (self.targets / f"g{i}.fasta").write_text(content)
        self.ref = self.root / "ref.fasta"
        self.ref.write_text(f">ref\n{self.a+self.b+self.c}\n")
        self.out = self.root / "results"
        self.out.mkdir()

    def tearDown(self):
        self.temp.cleanup()

    def perform(self, kind, **config):
        state, task = engine.submit(dict(kind=kind, output=str(self.out), **config))
        code = engine.execute(state, task)
        record = engine.load_job(state, task)
        self.assertEqual(code, 0, record["message"] + record["log"])
        return record["result"]

    def build(self):
        return self.perform("build", input=str(self.targets), name="targets", exclude_plasmid=False)["main"]

    def config(self, input_file, db, policy="absent", name="selected", **changes):
        values = dict(input=str(input_file), db=db, policy=policy, name=name,
                      identity=0.0, coverage=0.0, min_length=1, evalue=1e-5, threads=1,
                      export_csv=False, export_raw=False, export_rejected=False)
        values.update(changes)
        return values

    def test_three_nodes_common_then_background_with_no_extra_visible_files(self):
        chunks = self.perform("split", input=str(self.ref), name="chunks", window=500, step=500)["main"]
        target_db = self.build()
        self.assertEqual(engine.inspect_db(target_db)["genome_count"], 3)
        common = self.perform("compare", **self.config(chunks, target_db, policy="common", name="common",
                               identity=99.0, coverage=99.0, min_length=100, evalue=1e-200))
        self.assertEqual(common["output_count"], 2)
        # 重复拷贝不能增加目标基因组支持份数。
        self.assertEqual(common["preview"][0]["命中基因组数"], 3)
        background = self.root / "background.fa"
        background.write_text(f">bg_plasmid\n{self.a}\n")
        bg_db = self.perform("build", input=str(background), name="background", exclude_plasmid=False)["main"]
        before = {f["path"]: Path(f["path"]).stat().st_mtime_ns for f in engine.inspect_db(bg_db)["files"]}
        result = self.perform("compare", **self.config(common["main"], bg_db, name="final"))
        self.assertEqual(result["output_count"], 1)
        self.assertEqual(list(engine.fasta_records(result["main"]))[0][1], self.b)
        self.assertEqual(before, {f["path"]: Path(f["path"]).stat().st_mtime_ns for f in engine.inspect_db(bg_db)["files"]})
        self.assertEqual(result["files"], [str(self.out / "final.fasta")])

    def test_all_optional_exports_and_original_query_names(self):
        database = self.build()
        result = self.perform("compare", **self.config(self.ref, database, policy="present", name="tables",
                       export_csv=True, export_raw=True, export_rejected=True))
        self.assertEqual(len(result["files"]), 4)
        with Path(result["files"][1]).open(encoding="utf-8-sig") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(rows[0]["序列编号"], "ref")
        first = Path(result["files"][2]).read_text().splitlines()[0].split("\t")[0]
        self.assertEqual(first, "ref")
        self.assertEqual(Path(result["files"][3]).stat().st_size, 0)

    def test_user_output_names_do_not_conflict_with_internal_files(self):
        database = self.build()
        for name in ("queries.fasta", "rejected.fasta", "selected.fasta"):
            with self.subTest(name=name):
                result = self.perform("compare", **self.config(self.ref, database,
                                       policy="present", name=name))
                self.assertEqual(result["output_count"], 1)
                self.assertEqual(list(engine.fasta_records(result["main"]))[0][1], self.a+self.b+self.c)

    def test_external_existing_database_and_empty_query(self):
        prefix = self.root / "external"
        subprocess.run([shutil.which("makeblastdb"), "-in", self.ref.name, "-dbtype", "nucl",
                        "-out", prefix.name], cwd=self.root, check=True, capture_output=True)
        result = self.perform("compare", **self.config(self.ref, str(prefix), policy="present"))
        self.assertEqual(result["output_count"], 1)
        with self.assertRaisesRegex(ValueError, "基因组归属"):
            engine.submit(dict(kind="compare", output=str(self.out),
                               **self.config(self.ref, str(prefix), policy="common", name="not_created")))
        empty = self.root / "zero.fasta"
        empty.write_text("")
        result = self.perform("compare", **self.config(empty, str(prefix), name="zero"))
        self.assertEqual(result["output_count"], 0)
        self.assertEqual(Path(result["main"]).stat().st_size, 0)

    def test_duplicate_queries_fail_and_no_partial_output(self):
        database = self.build()
        duplicate = self.root / "duplicate.fa"
        duplicate.write_text(f">same\n{self.a}\n>same\n{self.b}\n")
        state, task = engine.submit(dict(kind="compare", output=str(self.out), **self.config(duplicate, database)))
        self.assertEqual(engine.execute(state, task), 1)
        self.assertIn("重复", engine.load_job(state, task)["message"])
        self.assertFalse((self.out / "selected.fasta").exists())

    def test_only_plasmid_file_is_rejected_when_excluded(self):
        source = self.root / "plasmid.fa"
        source.write_text(f">plasmid\n{self.a}\n")
        state, task = engine.submit(dict(kind="build", input=str(source), output=str(self.out),
                                        name="no_records", exclude_plasmid=True))
        self.assertEqual(engine.execute(state, task), 1)
        self.assertFalse(list(self.out.glob("no_records.*")))


class PrimerTests(unittest.TestCase):
    def test_merge_overlapping_windows_and_design_taqman_primers(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            demo_ref = Path(__file__).resolve().parents[1] / "demo" / "reference.fasta"
            # 用节点 01 切出重叠窗口（500/100 bp），再交由节点 04 自动合并并设计 TaqMan 引物
            state, task = engine.submit(dict(kind="split", input=str(demo_ref), output=str(root),
                                            name="overlap.fasta", window=500, step=100))
            self.assertEqual(engine.execute(state, task), 0)
            p_cfg = dict(
                kind="primer", input=str(root / "overlap.fasta"), output=str(root), name="primers",
                merge_overlaps=True, pick_probe=True, export_merged=True,
                product_min=80, product_max=200, primer_min_size=18, primer_max_size=25,
                tm_min=58.0, tm_max=62.0, gc_min=40.0, gc_max=60.0,
                probe_tm_min=66.0, probe_tm_max=72.0, num_return=3,
            )
            state, task = engine.submit(p_cfg)
            self.assertEqual(engine.execute(state, task), 0)
            res = engine.load_job(state, task)["result"]
            self.assertEqual(res["input_count"], 11)
            self.assertEqual(res["region_count"], 1)
            self.assertEqual(res["success_regions"], 1)
            self.assertGreaterEqual(res["output_count"], 1)
            self.assertTrue((root / "primers.csv").is_file())
            self.assertTrue((root / "primers_候选区域.fasta").is_file())
            with (root / "primers.csv").open(encoding="utf-8-sig") as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(rows[0]["设计状态"], "成功")
            self.assertTrue(rows[0]["上游引物(5'-3')"])
            self.assertTrue(rows[0]["TaqMan探针(5'-3')"])
            # 重名保护：不能覆盖已有 CSV
            with self.assertRaisesRegex(ValueError, "已存在"):
                engine.submit(p_cfg)

    def test_primer_empty_input_and_sybr_mode_without_probe(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            empty = root / "empty.fasta"
            empty.write_text("")
            base = dict(
                kind="primer", input=str(empty), output=str(root), name="zero.csv",
                merge_overlaps=True, pick_probe=False, export_merged=False,
                product_min=80, product_max=200, primer_min_size=18, primer_max_size=25,
                tm_min=58.0, tm_max=62.0, gc_min=40.0, gc_max=60.0,
                probe_tm_min=66.0, probe_tm_max=72.0, num_return=2,
            )
            state, task = engine.submit(base)
            self.assertEqual(engine.execute(state, task), 0)
            res = engine.load_job(state, task)["result"]
            self.assertEqual(res["region_count"], 0)
            self.assertEqual(res["output_count"], 0)

    def test_standalone_merge_and_topk_primer_cap(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            demo_ref = Path(__file__).resolve().parents[1] / "demo" / "reference.fasta"
            seq = list(engine.fasta_records(demo_ref))[0][1]
            multi = root / "multi_regions.fasta"
            multi.write_text(
                f">r1 source=chr1 start=1 end=500\n{seq[:500]}\n"
                f">r2 source=chr1 start=2001 end=2500\n{seq[500:1000]}\n"
                f">r3 source=chr1 start=4001 end=4500\n{seq[1000:1500]}\n",
                encoding="utf-8",
            )
            # 1) 独立合并模式（不运行 Primer3）
            st1, tk1 = engine.submit(dict(
                kind="merge", input=str(multi), output=str(root), name="only_candidates.fasta",
                merge_overlaps=True, export_csv=True,
            ))
            self.assertEqual(engine.execute(st1, tk1), 0)
            m_res = engine.load_job(st1, tk1)["result"]
            self.assertEqual(m_res["region_count"], 3)
            self.assertTrue((root / "only_candidates.fasta").is_file())
            self.assertTrue((root / "only_candidates_坐标.csv").is_file())

            # 2) Top-K 优选截断：max_targets=1 时只对 1 个区域设计引物，但候选 FASTA 仍完整保留 3 个区域
            st2, tk2 = engine.submit(dict(
                kind="primer", input=str(multi), output=str(root), name="capped.csv",
                merge_overlaps=True, pick_probe=True, export_merged=True, max_targets=1,
                product_min=80, product_max=200, primer_min_size=18, primer_max_size=25,
                tm_min=58.0, tm_max=62.0, gc_min=40.0, gc_max=60.0,
                probe_tm_min=66.0, probe_tm_max=72.0, num_return=2,
            ))
            self.assertEqual(engine.execute(st2, tk2), 0)
            p_res = engine.load_job(st2, tk2)["result"]
            self.assertEqual(p_res["region_count"], 3)
            self.assertEqual(p_res["evaluated_regions"], 1)
            self.assertEqual(p_res["skipped_overflow_regions"], 2)
            saved_regions = list(engine.fasta_records(root / "capped_候选区域.fasta"))
            self.assertEqual(len(saved_regions), 3)


if __name__ == "__main__":
    unittest.main(verbosity=2)
