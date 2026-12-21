"""五个确定性操作：切窗、建核酸库、BLAST 筛选（含快速排他与剔除诊断）、独立区域合并、合并与 Primer3 引物探针设计。"""
import csv
import json
import math
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import time
from contextlib import contextmanager
from pathlib import Path
from uuid import uuid4

ROOT = Path(__file__).resolve().parent
FASTA_EXT = {".fa", ".fna", ".fasta"}
DNA = re.compile(r"[ACGTRYSWKMBDHVN]+", re.IGNORECASE)
SUBJECT = re.compile(r"^SW_g(\d+)_r\d+$")
TITLE = re.compile(r"SW1_genomes_(\d+)_records_(\d+)")
CHUNK_META = re.compile(r"source=(\S+)\s+start=(\d+)\s+end=(\d+)")
OUTFMT = "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore nident"


@contextmanager
def connect(path):
    db = sqlite3.connect(str(path), timeout=30)
    db.row_factory = sqlite3.Row
    db.execute("PRAGMA busy_timeout=30000")
    try:
        with db:
            yield db
    finally:
        db.close()


def state_path(output):
    return Path(output) / ".targetworkbench" / "state.sqlite"


def init_state(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with connect(path) as db:
        db.execute("""CREATE TABLE IF NOT EXISTS jobs (
            id TEXT PRIMARY KEY, kind TEXT, created REAL, updated REAL,
            config TEXT, status TEXT, message TEXT, result TEXT DEFAULT '{}', log TEXT DEFAULT '')""")
        db.execute("CREATE TABLE IF NOT EXISTS reservations (name TEXT PRIMARY KEY, job TEXT)")


def load_job(state, task_id):
    with connect(state) as db:
        row = db.execute("SELECT * FROM jobs WHERE id=?", (task_id,)).fetchone()
    if row is None:
        raise ValueError("找不到本次操作记录")
    result = dict(row)
    result["config"] = json.loads(result["config"])
    result["result"] = json.loads(result["result"])
    return result


def latest_job(output, kind):
    path = state_path(output)
    if not path.is_file():
        return None
    db = sqlite3.connect(path.as_uri() + "?mode=ro", uri=True, timeout=30)
    try:
        row = db.execute("SELECT id FROM jobs WHERE kind=? ORDER BY created DESC LIMIT 1", (kind,)).fetchone()
    finally:
        db.close()
    return (path, row[0]) if row else None


def update_job(state, task_id, status, message, result=None, log=None):
    with connect(state) as db:
        db.execute("UPDATE jobs SET status=?, message=?, updated=? WHERE id=?",
                   (status, message, time.time(), task_id))
        if result is not None:
            db.execute("UPDATE jobs SET result=? WHERE id=?", (json.dumps(result, ensure_ascii=False), task_id))
        if log is not None:
            db.execute("UPDATE jobs SET log=? WHERE id=?", (log[-16000:], task_id))


def fasta_records(path):
    """逐条解析 FASTA；占用内存取决于单条记录大小。"""
    header, parts = None, []
    with Path(path).open(encoding="utf-8-sig") as handle:
        for number, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    if not parts:
                        raise ValueError(f"{path}：记录 {header} 的序列为空")
                    yield header, "".join(parts)
                header, parts = line[1:].strip(), []
                if not header:
                    raise ValueError(f"{path} 第 {number} 行标题为空")
            else:
                if header is None or not DNA.fullmatch(line):
                    raise ValueError(f"{path} 第 {number} 行不是有效 DNA FASTA")
                parts.append(line.upper())
    if header is None or not parts:
        raise ValueError(f"{path} 没有完整的序列记录")
    yield header, "".join(parts)


def absolute_file(value, label):
    path = Path(str(value).strip()).expanduser()
    if not str(value).strip() or not path.is_absolute() or not path.is_file():
        raise ValueError(f"{label}须填写已存在的绝对文件路径")
    return path.resolve()


def output_directory(value):
    path = Path(str(value).strip()).expanduser()
    if not str(value).strip() or not path.is_absolute() or not path.is_dir():
        raise ValueError("输出目录须填写已存在的绝对目录")
    return path.resolve()


def file_signature(path):
    stat = Path(path).stat()
    return {"path": str(Path(path).resolve()), "size": stat.st_size, "mtime": stat.st_mtime_ns}


def check_signature(item):
    if file_signature(item["path"]) != item:
        raise ValueError(f"输入文件在提交后发生变化：{item['path']}")


def filename(value, fasta=False, csv_file=False):
    name = str(value).strip()
    if not name or name in {".", ".."} or name.startswith(".") or any(c in name for c in '/\\:*?"<>|'):
        raise ValueError("名称只填写文件名，不含文件夹或特殊路径字符")
    if len(name) > 100:
        raise ValueError("名称最长 100 个字符")
    if fasta and Path(name).suffix.lower() not in FASTA_EXT:
        name += ".fasta"
    if csv_file and Path(name).suffix.lower() != ".csv":
        name += ".csv"
    if not fasta and not csv_file and Path(name).suffix:
        raise ValueError("数据库名称不带扩展名，例如 target_db")
    if not fasta and not csv_file and not re.fullmatch(r"[A-Za-z0-9_-]+", name):
        raise ValueError("数据库名称请用英文字母、数字、下划线或短横线，例如 target_db")
    return name


def tool(name):
    executable = shutil.which(name)
    if not executable:
        raise ValueError(f"当前环境找不到 {name}，请先激活含 BLAST+ 的环境")
    return str(Path(executable).resolve())


def db_argument(prefix):
    return '"' + str(prefix) + '"' if any(c.isspace() for c in str(prefix)) else str(prefix)


def has_blast_db_files(prefix):
    """判断给定路径是否为已构建的 BLAST+ 核酸数据库前缀。"""
    p = Path(str(prefix).strip()).expanduser()
    if not str(prefix).strip() or p.is_dir() or p.is_file():
        return False
    extensions = {".nhr", ".nin", ".nsq", ".ndb", ".not", ".ntf", ".nto", ".njs", ".nal"}
    if not p.parent.is_dir():
        return False
    return any(f.is_file() and f.suffix.lower() in extensions for f in p.parent.glob(p.name + ".*"))


def inspect_db(prefix, executable=None):
    path = Path(str(prefix).strip()).expanduser()
    if not str(prefix).strip() or not path.is_absolute():
        raise ValueError("数据库填写绝对前缀，例如 /data/db/background，包含库名")
    path = path.resolve()
    if any(c.isspace() for c in str(path)):
        raise ValueError("BLAST+ 数据库路径请使用不含空格的目录和库名")
    command = [executable or tool("blastdbcmd"), "-db", db_argument(path), "-dbtype", "nucl", "-info"]
    try:
        info = subprocess.run(command, check=True, capture_output=True, text=True).stdout
    except subprocess.CalledProcessError as exc:
        raise ValueError("无法打开该核酸数据库，请检查库前缀和配套文件。" + exc.stderr.strip()[:800]) from exc
    count = re.search(r"([\d,]+)\s+sequences?;", info)
    if not count or int(count[1].replace(",", "")) < 1:
        raise ValueError("数据库为空或无法读取序列数")
    volumes = [path]
    in_volumes = False
    for line in info.splitlines():
        if line.strip() == "Volumes:":
            in_volumes = True
        elif in_volumes and line.strip():
            volume = Path(line.strip())
            volumes.append(volume if volume.is_absolute() else path.parent / volume)
    extensions = {".nhr", ".nin", ".nsq", ".ndb", ".not", ".ntf", ".nto", ".njs", ".nal", ".nog", ".nsd", ".nsi"}
    files = {p.resolve() for volume in volumes for p in volume.parent.glob(volume.name + ".*")
             if p.is_file() and p.suffix in extensions}
    if not files:
        raise ValueError("找不到数据库索引文件")
    title = TITLE.search(info)
    return {"prefix": str(path), "sequence_count": int(count[1].replace(",", "")),
            "genome_count": int(title[1]) if title else None,
            "files": [file_signature(p) for p in sorted(files)]}


def validate(config):
    config = dict(config)
    kind = config["kind"]
    out = output_directory(config["output"])
    config["output"] = str(out)
    name = filename(config["name"], fasta=kind in {"split", "compare", "merge"}, csv_file=kind == "primer")
    config["name"] = name
    if kind in {"split", "compare", "primer", "merge"}:
        source = absolute_file(config["input"], "输入 FASTA")
        config["input"] = str(source)
        config["input_signature"] = file_signature(source)
    if kind == "split":
        for key in ("window", "step"):
            if type(config[key]) is not int or config[key] < 1:
                raise ValueError("切割长度和步长须为正整数")
        if config["step"] > config["window"]:
            raise ValueError("步长不能大于切割长度")
    elif kind == "build":
        if any(c.isspace() for c in str(out)):
            raise ValueError("BLAST+ 建库输出目录请使用不含空格的路径")
        source = Path(config["input"]).expanduser()
        if not source.is_absolute() or not source.exists():
            raise ValueError("建库输入须为已存在的 FASTA 文件或目录绝对路径")
        if source.is_file():
            paths = [source] if source.suffix.lower() in FASTA_EXT else []
        else:
            paths = sorted(p for p in source.rglob("*") if p.is_file() and p.suffix.lower() in FASTA_EXT
                           and ".targetworkbench" not in p.parts)
        if not paths:
            raise ValueError("输入中没有 .fasta、.fna 或 .fa 文件")
        config["input_files"] = [file_signature(p) for p in paths]
        config["makeblastdb"] = tool("makeblastdb")
    elif kind == "compare":
        if config["policy"] not in {"absent", "present", "common"}:
            raise ValueError("未知筛选方式")
        if type(config["threads"]) is not int or config["threads"] < 1:
            raise ValueError("线程数须为正整数")
        if type(config["min_length"]) is not int or config["min_length"] < 1:
            raise ValueError("最小比对长度须为正整数")
        for key in ("identity", "coverage", "evalue"):
            value = config[key]
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                raise ValueError("比对参数须为有限数字")
        if not 0 <= config["identity"] <= 100 or not 0 <= config["coverage"] <= 100 or config["evalue"] <= 0:
            raise ValueError("一致性与覆盖率须在 0–100%，E-value 须大于零")
        config["blastn"] = tool("blastn")
        config["database"] = inspect_db(config["db"])
        config["db"] = config["database"]["prefix"]
        if config["policy"] == "common" and not config["database"]["genome_count"]:
            raise ValueError("该库没有基因组归属标记。共同命中统计需使用节点 02 构建的库；普通有命中或无命中筛选可直接使用外部已有库。")
    elif kind == "merge":
        config["merge_overlaps"] = bool(config.get("merge_overlaps", True))
        config["export_csv"] = bool(config.get("export_csv", True))
    elif kind == "primer":
        try:
            import primer3  # noqa: F401
        except ImportError as exc:
            raise ValueError("当前环境未安装 primer3-py，请先运行 pip install primer3-py") from exc
        int_keys = ("product_min", "product_max", "primer_min_size", "primer_max_size", "num_return")
        for key in int_keys:
            if type(config.get(key)) is not int or config[key] < 1:
                raise ValueError("产物长度、引物长度和返回组数须为正整数")
        if config["product_min"] > config["product_max"]:
            raise ValueError("最小产物长度不能大于最大产物长度")
        if config["primer_min_size"] > config["primer_max_size"]:
            raise ValueError("最短引物长度不能大于最长引物长度")
        if config["num_return"] > 20:
            raise ValueError("每条靶标最多返回 20 组引物")
        max_targets = config.get("max_targets", 0)
        if type(max_targets) is not int or max_targets < 0:
            raise ValueError("最大设计靶标数须为非负整数")
        config["max_targets"] = max_targets
        float_keys = ("tm_min", "tm_max", "gc_min", "gc_max")
        for key in float_keys:
            val = config.get(key)
            if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
                raise ValueError("Tm 与 GC 参数须为有限数字")
        if config["tm_min"] > config["tm_max"]:
            raise ValueError("最低 Tm 不能高于最高 Tm")
        if not 0 <= config["gc_min"] <= config["gc_max"] <= 100:
            raise ValueError("GC 含量须在 0–100% 且最小值不大于最大值")
        config["merge_overlaps"] = bool(config.get("merge_overlaps", True))
        config["pick_probe"] = bool(config.get("pick_probe", True))
        config["export_merged"] = bool(config.get("export_merged", True))
        if config["pick_probe"]:
            for key in ("probe_tm_min", "probe_tm_max"):
                val = config.get(key)
                if isinstance(val, bool) or not isinstance(val, (int, float)) or not math.isfinite(val):
                    raise ValueError("探针 Tm 参数须为有限数字")
            if config["probe_tm_min"] > config["probe_tm_max"]:
                raise ValueError("探针最低 Tm 不能高于最高 Tm")
    else:
        raise ValueError("未知操作")
    target = out / name
    config["target"] = str(target)
    stem = target.stem
    artifacts = [target]
    if kind == "compare":
        if config.get("export_csv"):
            artifacts.append(out / f"{stem}_筛选明细.csv")
        if config.get("export_raw"):
            artifacts.append(out / f"{stem}_BLAST命中.tsv")
        if config.get("export_rejected"):
            artifacts.append(out / f"{stem}_未保留.fasta")
    elif kind == "merge":
        if config.get("export_csv"):
            artifacts.append(out / f"{stem}_坐标.csv")
    elif kind == "primer":
        if config.get("export_merged"):
            artifacts.append(out / f"{stem}_候选区域.fasta")
    if kind == "build":
        if any(out.glob(name + ".*")) or target.exists():
            raise ValueError("这个数据库名称已存在，请换一个名称")
    elif any(p.exists() for p in artifacts):
        raise ValueError("输出名称已存在，请换名，避免覆盖已有结果")
    config["outputs"] = [str(p) for p in artifacts]
    return config


def submit(config):
    config = validate(config)
    state = state_path(config["output"])
    init_state(state)
    task_id = uuid4().hex
    with connect(state) as db:
        db.execute("INSERT INTO jobs (id,kind,created,updated,config,status,message) VALUES (?,?,?,?,?,?,?)",
                   (task_id, config["kind"], time.time(), time.time(), json.dumps(config, ensure_ascii=False), "waiting", "正在启动"))
        try:
            for name in config["outputs"]:
                db.execute("INSERT INTO reservations VALUES (?,?)", (name, task_id))
        except sqlite3.IntegrityError as exc:
            raise ValueError("这个输出名称已有任务正在使用，请等待完成或换名") from exc
    return state, task_id


def launch(state, task_id):
    try:
        return subprocess.Popen([sys.executable, str(ROOT / "worker.py"), str(state), task_id],
                                stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                stderr=subprocess.DEVNULL, start_new_session=True)
    except OSError as exc:
        update_job(state, task_id, "failed", f"启动失败：{exc}")
        with connect(state) as db:
            db.execute("DELETE FROM reservations WHERE job=?", (task_id,))
        raise


def split_reference(config, work):
    check_signature(config["input_signature"])
    count, records, short = 0, 0, 0
    result = work / config["name"]
    with result.open("x", encoding="utf-8") as output:
        for index, (header, sequence) in enumerate(fasta_records(config["input"]), 1):
            records += 1
            if len(sequence) < config["window"]:
                short += 1
            for start in range(0, len(sequence) - config["window"] + 1, config["step"]):
                count += 1
                output.write(
                    f">ref{index:06d}_{start+1}_{start+config['window']} "
                    f"source={header.split()[0]} start={start+1} end={start+config['window']}\n"
                    f"{sequence[start:start+config['window']]}\n"
                )
    if count == 0:
        raise ValueError("没有完整窗口，请检查参考序列长度和切割长度")
    check_signature(config["input_signature"])
    return {"input_records": records, "output_count": count, "short_records": short,
            "main": config["target"], "preview": []}, [(result, Path(config["target"]))]


def run_command(command, work):
    with (work / "tool.log").open("a", encoding="utf-8") as log:
        log.write(repr(command) + "\n")
        log.flush()
        subprocess.run(command, cwd=work, check=True, stdout=log, stderr=subprocess.STDOUT)


def build_database(config, work):
    records = 0
    genomes = 0
    merged = work / "input.fasta"
    with merged.open("x", encoding="utf-8") as output:
        for index, item in enumerate(config["input_files"], 1):
            check_signature(item)
            count = 0
            for record_index, (header, sequence) in enumerate(fasta_records(item["path"]), 1):
                if config.get("exclude_plasmid") and "plasmid" in header.lower():
                    continue
                output.write(f">SW_g{index:06d}_r{record_index:06d} original={header}\n{sequence}\n")
                records += 1
                count += 1
            if count == 0:
                raise ValueError(f"{item['path']} 没有可用于建库的记录，请检查质粒排除选项")
            check_signature(item)
            genomes += 1
    db_folder = work / "database"
    db_folder.mkdir()
    run_command([config["makeblastdb"], "-in", "input.fasta", "-dbtype", "nucl",
                 "-parse_seqids", "-title", f"SW1_genomes_{genomes}_records_{records}",
                 "-out", "database/" + config["name"]], work)
    files = sorted(db_folder.glob(config["name"] + ".*"))
    if not files:
        raise ValueError("建库程序未生成数据库文件")
    return {"genome_files": genomes, "sequence_count": records, "main": config["target"],
            "output_count": len(files), "preview": []}, [(p, Path(config["output"]) / p.name) for p in files]


def query_records(path):
    if Path(path).stat().st_size:
        yield from fasta_records(path)


def _summarize_rejections(counts, policy, total):
    """基于本地临时 SQLite 统计被剔除片段的命中分布（仅统计指标，不含序列）。"""
    if policy != "absent" or total == 0:
        return {}
    rej_total = counts.execute("SELECT COUNT(*) FROM queries WHERE hits > 0").fetchone()[0]
    if rej_total == 0:
        return {"rejected_total": 0}
    short_lt250 = counts.execute("SELECT COUNT(*) FROM queries WHERE hits > 0 AND aligned < 250").fetchone()[0]
    low_cov_lt50 = counts.execute("SELECT COUNT(*) FROM queries WHERE hits > 0 AND coverage < 50.0").fetchone()[0]
    mod_id_lt90 = counts.execute("SELECT COUNT(*) FROM queries WHERE hits > 0 AND identity < 90.0").fetchone()[0]
    high_full = counts.execute(
        "SELECT COUNT(*) FROM queries WHERE hits > 0 AND identity >= 95.0 AND coverage >= 80.0"
    ).fetchone()[0]
    top_rows = counts.execute(
        "SELECT subject, COUNT(*) AS cnt FROM queries WHERE hits > 0 GROUP BY subject ORDER BY cnt DESC LIMIT 5"
    ).fetchall()
    return {
        "rejected_total": rej_total,
        "short_alignment_lt250": short_lt250,
        "low_coverage_lt50": low_cov_lt50,
        "moderate_identity_lt90": mod_id_lt90,
        "high_full_hit_ge95_cov80": high_full,
        "top_subjects": [{"subject": r[0], "count": r[1]} for r in top_rows],
    }


def compare(config, work):
    check_signature(config["input_signature"])
    for item in config["database"]["files"]:
        check_signature(item)
    query = work / "queries.fasta"
    evidence = work / "hits.tsv"
    table = work / "counts.sqlite"
    counts = sqlite3.connect(table)
    try:
        counts.execute("""CREATE TABLE queries (id TEXT PRIMARY KEY, original TEXT UNIQUE, length INTEGER,
                       hits INTEGER DEFAULT 0, genomes INTEGER DEFAULT 0, subject TEXT DEFAULT '',
                       identity REAL DEFAULT 0, coverage REAL DEFAULT 0, aligned INTEGER DEFAULT 0, evalue REAL DEFAULT 0)""")
        counts.execute("CREATE TABLE supports (query TEXT, genome TEXT, PRIMARY KEY(query,genome))")
        total = 0
        with query.open("x", encoding="utf-8") as handle:
            for number, (header, sequence) in enumerate(query_records(config["input"]), 1):
                qid = f"q{number:08d}"
                try:
                    counts.execute("INSERT INTO queries(id,original,length) VALUES (?,?,?)",
                                   (qid, header.split()[0], len(sequence)))
                except sqlite3.IntegrityError as exc:
                    raise ValueError("输入 FASTA 的序列编号重复，请先给每条记录唯一编号") from exc
                handle.write(f">{qid}\n{sequence}\n")
                total += 1
        counts.commit()

        # 快速排他优化：在无覆盖率与长度后置阈值（如 DB3 背景严筛 0%/0%/1bp）且不导出原始 TSV 时，
        # 任意一条通过 -evalue 的 BLAST 命中即严格构成合格命中，限制 max_target_seqs=5 与全量结果 100% 等价，
        # 可大幅减少大型细菌全库的磁盘 I/O 与运行耗时。
        fast_exclusion = (
            config["policy"] in {"absent", "present"}
            and config["identity"] <= 0.0
            and config["coverage"] <= 0.0
            and config["min_length"] <= 1
            and not config.get("export_raw")
        )
        max_target_seqs = 5 if fast_exclusion else max(5, config["database"]["sequence_count"])

        if total:
            run_command([config["blastn"], "-task", "blastn", "-query", "queries.fasta",
                         "-db", db_argument(config["db"]), "-out", "hits.tsv", "-outfmt", OUTFMT,
                         "-evalue", str(config["evalue"]), "-perc_identity", str(config["identity"]),
                         "-max_target_seqs", str(max_target_seqs),
                         "-num_threads", str(config["threads"])], work)
        else:
            evidence.write_text("", encoding="utf-8")
        for item in config["database"]["files"]:
            check_signature(item)
        with evidence.open(encoding="utf-8") as handle:
            for line in handle:
                if not line.strip():
                    continue
                fields = line.rstrip().split("\t")
                if len(fields) != 11:
                    raise ValueError("BLAST 输出列数不符")
                qid, subject = fields[:2]
                query_row = counts.execute("SELECT length FROM queries WHERE id=?", (qid,)).fetchone()
                if not query_row:
                    raise ValueError("比对结果中出现未知查询编号")
                length = int(fields[3])
                identity = 100 * int(fields[10]) / length
                coverage = 100 * (abs(int(fields[5]) - int(fields[4])) + 1) / query_row[0]
                evalue = float(fields[8])
                if not (identity >= config["identity"] and coverage >= config["coverage"]
                        and length >= config["min_length"] and evalue <= config["evalue"]):
                    continue
                counts.execute("""UPDATE queries SET hits=hits+1, subject=CASE WHEN hits=0 THEN ? ELSE subject END,
                    identity=CASE WHEN hits=0 THEN ? ELSE identity END,
                    coverage=CASE WHEN hits=0 THEN ? ELSE coverage END,
                    aligned=CASE WHEN hits=0 THEN ? ELSE aligned END,
                    evalue=CASE WHEN hits=0 THEN ? ELSE evalue END WHERE id=?""",
                    (subject, identity, coverage, length, evalue, qid))
                if config["policy"] == "common":
                    match = SUBJECT.fullmatch(subject.removeprefix("lcl|"))
                    if not match or not 1 <= int(match[1]) <= config["database"]["genome_count"]:
                        raise ValueError("数据库序列编号与共同命中统计格式不一致")
                    counts.execute("INSERT OR IGNORE INTO supports VALUES (?,?)", (qid, match[1]))
        counts.execute("UPDATE queries SET genomes=(SELECT COUNT(*) FROM supports WHERE supports.query=queries.id)")
        counts.commit()
        diagnostics = _summarize_rejections(counts, config["policy"], total)

        kept, preview = 0, []
        selected = work / "selected.fasta"
        rejected = work / "rejected.fasta"
        report = work / "details.csv"
        columns = ["序列编号", "序列长度", "合格命中数", "命中基因组数", "保留", "说明",
                   "首个命中编号", "一致性百分比", "覆盖率百分比", "比对长度", "E-value"]
        with selected.open("x", encoding="utf-8") as output, rejected.open("x", encoding="utf-8") as excluded, \
                report.open("x", encoding="utf-8-sig", newline="") as csv_file:
            writer = csv.DictWriter(csv_file, fieldnames=columns)
            writer.writeheader()
            for number, (header, sequence) in enumerate(query_records(config["input"]), 1):
                row = counts.execute("SELECT * FROM queries WHERE id=?", (f"q{number:08d}",)).fetchone()
                _, original, size, hits, genomes, subject, identity, coverage, aligned, evalue = row
                keep = (hits == 0) if config["policy"] == "absent" else (hits > 0)
                if config["policy"] == "common":
                    keep = genomes == config["database"]["genome_count"]
                description = "无合格命中" if hits == 0 else "存在合格命中"
                if config["policy"] == "common":
                    description = f"{genomes}/{config['database']['genome_count']} 份基因组支持"
                item = dict(zip(columns, [original, size, hits, genomes if config["policy"] == "common" else None,
                                          "是" if keep else "否", description, subject,
                                          round(identity, 4) if hits else None,
                                          round(coverage, 4) if hits else None, aligned if hits else None,
                                          evalue if hits else None]))
                writer.writerow(item)
                if len(preview) < 200:
                    preview.append(item)
                (output if keep else excluded).write(f">{header}\n{sequence}\n")
                kept += keep
        publications = [(selected, Path(config["target"]))]
        optional_sources = []
        if config.get("export_csv"):
            optional_sources.append(report)
        if config.get("export_raw"):
            export_hits = work / "export_hits.tsv"
            with evidence.open(encoding="utf-8") as raw, export_hits.open("x", encoding="utf-8") as exported:
                for line in raw:
                    if not line.strip():
                        continue
                    qid, rest = line.split("\t", 1)
                    original = counts.execute("SELECT original FROM queries WHERE id=?", (qid,)).fetchone()[0]
                    exported.write(original + "\t" + rest)
            optional_sources.append(export_hits)
        if config.get("export_rejected"):
            optional_sources.append(rejected)
        publications.extend(zip(optional_sources, map(Path, config["outputs"][1:])))
        check_signature(config["input_signature"])
        return {
            "input_count": total,
            "output_count": kept,
            "rejected_count": total - kept,
            "main": config["target"],
            "preview": preview,
            "table_total": total,
            "policy": config["policy"],
            "fast_exclusion": fast_exclusion,
            "diagnostics": diagnostics,
        }, publications
    finally:
        counts.close()


def _gc_percent(seq):
    if not seq:
        return 0.0
    gc = sum(1 for ch in seq.upper() if ch in {"G", "C"})
    return round(100.0 * gc / len(seq), 2)


def merge_candidate_regions(records, merge_overlaps=True):
    """按参考记录和坐标合并重叠或相邻的滑窗片段；不含坐标元信息的序列原样保留。"""
    if not merge_overlaps:
        regions = []
        for _, (header, seq) in enumerate(records, 1):
            meta = CHUNK_META.search(header)
            if meta:
                src, st, ed = meta.group(1), int(meta.group(2)), int(meta.group(3))
            else:
                src, st, ed = header.split()[0], 1, len(seq)
            regions.append({"id": header.split()[0], "source": src, "start": st, "end": ed,
                            "window_count": 1, "sequence": seq})
        return regions

    grouped = {}
    plain = []
    for header, seq in records:
        meta = CHUNK_META.search(header)
        if meta:
            src, st, ed = meta.group(1), int(meta.group(2)), int(meta.group(3))
            if ed - st + 1 == len(seq):
                grouped.setdefault(src, []).append((st, ed, seq, header.split()[0]))
                continue
        plain.append({"id": header.split()[0], "source": header.split()[0],
                      "start": 1, "end": len(seq), "window_count": 1, "sequence": seq})

    merged = []
    for src, items in grouped.items():
        items.sort(key=lambda x: (x[0], x[1]))
        cur_st, cur_ed, cur_seq, _ = items[0]
        win_cnt = 1
        for st, ed, seq, _ in items[1:]:
            if st <= cur_ed + 1:
                if ed <= cur_ed:
                    win_cnt += 1
                    continue
                overlap = cur_ed - st + 1
                if overlap == 0 or cur_seq[-overlap:] == seq[:overlap]:
                    cur_seq = cur_seq + seq[overlap:]
                    cur_ed = ed
                    win_cnt += 1
                    continue
            merged.append({"source": src, "start": cur_st, "end": cur_ed,
                           "window_count": win_cnt, "sequence": cur_seq})
            cur_st, cur_ed, cur_seq, win_cnt = st, ed, seq, 1
        merged.append({"source": src, "start": cur_st, "end": cur_ed,
                       "window_count": win_cnt, "sequence": cur_seq})

    regions = []
    for idx, item in enumerate(merged, 1):
        item["id"] = f"Target_{idx:03d}"
        regions.append(item)
    regions.extend(plain)
    return regions


def rank_regions_for_primer3(regions, product_min=80, max_targets=0):
    """当候选合并区域过多时，按确定性生物物理准则排序并截取 Top-K 送入 Primer3（全量序列仍保留在 FASTA）。"""
    if max_targets <= 0 or len(regions) <= max_targets:
        return regions, 0

    def score_key(reg):
        seq = reg["sequence"].upper()
        length = len(seq)
        valid_len = 1 if length >= product_min else 0
        no_ambig = 1 if all(ch in "ACGT" for ch in seq) else 0
        in_sweet_spot = 1 if 200 <= length <= 3000 else 0
        gc_dist = -abs(_gc_percent(seq) - 50.0)
        return (valid_len, no_ambig, in_sweet_spot, reg["window_count"], round(gc_dist, 2), -abs(length - 800))

    ranked = sorted(regions, key=score_key, reverse=True)
    selected = ranked[:max_targets]
    return selected, len(regions) - len(selected)


def merge_regions_job(config, work):
    """不运行 Primer3 时，独立合并重叠候选片段并导出候选 FASTA 与坐标表 CSV。"""
    check_signature(config["input_signature"])
    raw_records = list(query_records(config["input"]))
    regions = merge_candidate_regions(raw_records, merge_overlaps=config["merge_overlaps"])

    fasta_out = work / "merged_regions.fasta"
    csv_out = work / "regions_coords.csv"
    columns = ["靶标编号", "来源记录", "起始坐标", "终止坐标", "靶标长度(bp)", "合并窗口数", "GC含量(%)"]
    preview = []

    with fasta_out.open("x", encoding="utf-8") as mf, \
            csv_out.open("x", encoding="utf-8-sig", newline="") as cf:
        writer = csv.DictWriter(cf, fieldnames=columns)
        writer.writeheader()
        for reg in regions:
            seq = reg["sequence"]
            gc = _gc_percent(seq)
            mf.write(
                f">{reg['id']} source={reg['source']} start={reg['start']} "
                f"end={reg['end']} length={len(seq)} windows={reg['window_count']}\n{seq}\n"
            )
            row = dict(zip(columns, [
                reg["id"], reg["source"], reg["start"], reg["end"], len(seq), reg["window_count"], gc
            ]))
            writer.writerow(row)
            if len(preview) < 200:
                preview.append(row)

    publications = [(fasta_out, Path(config["target"]))]
    if config.get("export_csv"):
        publications.append((csv_out, Path(config["outputs"][1])))
    check_signature(config["input_signature"])
    return {
        "input_count": len(raw_records),
        "region_count": len(regions),
        "output_count": len(regions),
        "main": config["target"],
        "coords_csv": config["outputs"][1] if config.get("export_csv") else "",
        "preview": preview,
    }, publications


def design_primers_job(config, work):
    import primer3

    check_signature(config["input_signature"])
    raw_records = list(query_records(config["input"]))
    regions = merge_candidate_regions(raw_records, merge_overlaps=config["merge_overlaps"])
    eval_regions, skipped_overflow = rank_regions_for_primer3(
        regions, product_min=config["product_min"], max_targets=config.get("max_targets", 0)
    )

    opt_size = int(round((config["primer_min_size"] + config["primer_max_size"]) / 2))
    opt_tm = round((config["tm_min"] + config["tm_max"]) / 2, 2)
    global_args = {
        "PRIMER_MIN_SIZE": config["primer_min_size"],
        "PRIMER_OPT_SIZE": opt_size,
        "PRIMER_MAX_SIZE": config["primer_max_size"],
        "PRIMER_MIN_TM": float(config["tm_min"]),
        "PRIMER_OPT_TM": opt_tm,
        "PRIMER_MAX_TM": float(config["tm_max"]),
        "PRIMER_MAX_DIFF_TM": 2.0,
        "PRIMER_MIN_GC": float(config["gc_min"]),
        "PRIMER_MAX_GC": float(config["gc_max"]),
        "PRIMER_PRODUCT_SIZE_RANGE": [[config["product_min"], config["product_max"]]],
        "PRIMER_NUM_RETURN": config["num_return"],
        "PRIMER_PICK_INTERNAL_OLIGO": 1 if config["pick_probe"] else 0,
    }
    if config["pick_probe"]:
        probe_opt_tm = round((config["probe_tm_min"] + config["probe_tm_max"]) / 2, 2)
        global_args.update({
            "PRIMER_INTERNAL_MIN_SIZE": 18,
            "PRIMER_INTERNAL_OPT_SIZE": 24,
            "PRIMER_INTERNAL_MAX_SIZE": 30,
            "PRIMER_INTERNAL_MIN_TM": float(config["probe_tm_min"]),
            "PRIMER_INTERNAL_OPT_TM": probe_opt_tm,
            "PRIMER_INTERNAL_MAX_TM": float(config["probe_tm_max"]),
            "PRIMER_INTERNAL_MIN_GC": 35.0,
            "PRIMER_INTERNAL_MAX_GC": 65.0,
        })

    columns = [
        "靶标编号", "来源记录", "起始坐标", "终止坐标", "靶标长度(bp)", "合并窗口数",
        "引物组序号", "设计状态", "上游引物(5'-3')", "上游Tm(℃)", "上游GC(%)",
        "下游引物(5'-3')", "下游Tm(℃)", "下游GC(%)",
        "TaqMan探针(5'-3')", "探针Tm(℃)", "探针GC(%)",
        "产物长度(bp)", "惩罚值", "说明",
    ]
    csv_out = work / "primers.csv"
    merged_fasta = work / "merged_regions.fasta"
    preview = []
    success_regions = 0
    total_pairs = 0

    # 全量合并区域始终写入 merged_regions.fasta，确保任何候选靶点都不因 Top-K 截断而丢失
    with merged_fasta.open("x", encoding="utf-8") as mf:
        for region in regions:
            seq = region["sequence"]
            mf.write(
                f">{region['id']} source={region['source']} start={region['start']} "
                f"end={region['end']} length={len(seq)} windows={region['window_count']}\n{seq}\n"
            )

    with csv_out.open("x", encoding="utf-8-sig", newline="") as cf:
        writer = csv.DictWriter(cf, fieldnames=columns)
        writer.writeheader()
        for region in eval_regions:
            seq = region["sequence"]
            if len(seq) < config["product_min"]:
                row = dict(zip(columns, [
                    region["id"], region["source"], region["start"], region["end"],
                    len(seq), region["window_count"], None, "序列过短",
                    "", None, None, "", None, None, "", None, None, None, None,
                    f"序列长度 {len(seq)} bp 小于最小产物长度 {config['product_min']} bp",
                ]))
                writer.writerow(row)
                if len(preview) < 200:
                    preview.append(row)
                continue

            res = primer3.design_primers(
                {"SEQUENCE_ID": region["id"], "SEQUENCE_TEMPLATE": seq},
                global_args,
            )
            n_pairs = int(res.get("PRIMER_PAIR_NUM_RETURNED", 0))
            if n_pairs > 0:
                success_regions += 1
                total_pairs += n_pairs
                for i in range(n_pairs):
                    probe_seq = res.get(f"PRIMER_INTERNAL_{i}_SEQUENCE", "") if config["pick_probe"] else ""
                    probe_tm = round(res[f"PRIMER_INTERNAL_{i}_TM"], 2) if probe_seq else None
                    probe_gc = round(res[f"PRIMER_INTERNAL_{i}_GC_PERCENT"], 2) if probe_seq else None
                    row = dict(zip(columns, [
                        region["id"], region["source"], region["start"], region["end"],
                        len(seq), region["window_count"], i + 1, "成功",
                        res[f"PRIMER_LEFT_{i}_SEQUENCE"],
                        round(res[f"PRIMER_LEFT_{i}_TM"], 2),
                        round(res[f"PRIMER_LEFT_{i}_GC_PERCENT"], 2),
                        res[f"PRIMER_RIGHT_{i}_SEQUENCE"],
                        round(res[f"PRIMER_RIGHT_{i}_TM"], 2),
                        round(res[f"PRIMER_RIGHT_{i}_GC_PERCENT"], 2),
                        probe_seq, probe_tm, probe_gc,
                        int(res[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"]),
                        round(res[f"PRIMER_PAIR_{i}_PENALTY"], 4),
                        "合格设计",
                    ]))
                    writer.writerow(row)
                    if len(preview) < 200:
                        preview.append(row)
            else:
                explain = res.get("PRIMER_PAIR_EXPLAIN") or res.get("PRIMER_LEFT_EXPLAIN") or "当前参数下未找到合格引物"
                row = dict(zip(columns, [
                    region["id"], region["source"], region["start"], region["end"],
                    len(seq), region["window_count"], None, "无合格设计",
                    "", None, None, "", None, None, "", None, None, None, None,
                    explain,
                ]))
                writer.writerow(row)
                if len(preview) < 200:
                    preview.append(row)

    publications = [(csv_out, Path(config["target"]))]
    if config.get("export_merged"):
        publications.append((merged_fasta, Path(config["outputs"][1])))
    check_signature(config["input_signature"])
    return {
        "input_count": len(raw_records),
        "region_count": len(regions),
        "evaluated_regions": len(eval_regions),
        "skipped_overflow_regions": skipped_overflow,
        "success_regions": success_regions,
        "output_count": total_pairs,
        "main": config["target"],
        "merged_fasta": config["outputs"][1] if config.get("export_merged") else "",
        "preview": preview,
    }, publications


def _publish_atomic(source, destination):
    """优先使用硬链接保证不覆盖语义；跨挂载点不支持硬链接时回退到独占写入 xb。"""
    try:
        os.link(source, destination)
    except FileExistsError:
        raise
    except OSError:
        with Path(source).open("rb") as src, Path(destination).open("xb") as dst:
            shutil.copyfileobj(src, dst)


def execute(state, task_id):
    task = load_job(state, task_id)
    config = task["config"]
    if task["status"] != "waiting":
        return 1
    with connect(state) as db:
        changed = db.execute(
            "UPDATE jobs SET status='running',message='正在执行' WHERE id=? AND status='waiting'", (task_id,)
        ).rowcount
    if not changed:
        return 1
    published = []
    try:
        with tempfile.TemporaryDirectory(prefix=task_id + "_", dir=state.parent) as directory:
            work = Path(directory)
            try:
                if config["kind"] == "split":
                    result, publications = split_reference(config, work)
                elif config["kind"] == "build":
                    result, publications = build_database(config, work)
                elif config["kind"] == "merge":
                    result, publications = merge_regions_job(config, work)
                elif config["kind"] == "primer":
                    result, publications = design_primers_job(config, work)
                else:
                    result, publications = compare(config, work)
                if config["kind"] == "build":
                    existing = list(Path(config["output"]).glob(config["name"] + ".*"))
                    if existing:
                        raise ValueError("同名数据库已存在，停止写入")
                for source, destination in publications:
                    _publish_atomic(source, destination)
                    published.append(destination)
                result["files"] = [str(p) for p in published]
                result["parameters"] = {key: config[key] for key in (
                    "window", "step", "policy", "identity", "coverage", "min_length", "evalue", "threads",
                    "merge_overlaps", "product_min", "product_max", "primer_min_size", "primer_max_size",
                    "tm_min", "tm_max", "gc_min", "gc_max", "pick_probe", "probe_tm_min", "probe_tm_max",
                    "num_return", "max_targets",
                ) if key in config}
                log_path = work / "tool.log"
                log = log_path.read_text(encoding="utf-8", errors="replace")[-16000:] if log_path.is_file() else ""
                update_job(state, task_id, "done", "已完成", result, log)
            except Exception as exc:
                for path in published:
                    path.unlink(missing_ok=True)
                log_path = work / "tool.log"
                log = log_path.read_text(encoding="utf-8", errors="replace")[-16000:] if log_path.is_file() else ""
                update_job(state, task_id, "failed", str(exc), log=log)
                return 1
    except Exception as exc:
        update_job(state, task_id, "failed", str(exc))
        return 1
    finally:
        with connect(state) as db:
            db.execute("DELETE FROM reservations WHERE job=?", (task_id,))
    return 0
