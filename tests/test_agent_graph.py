"""LangGraph 多智能体编排、参数解析、断点续跑、算力闸门与防幻觉隐私边界自动化测试。"""
import json
import os
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import engine
from agent_graph import execute_pipeline, parse_natural_language_request
from llm_client import TraceLogger
from schemas import LLMExtractedPatch, PipelineConfig, validate_pipeline_config

PROJECT_ROOT = Path(__file__).resolve().parents[1]


class FakeStructuredInvoker:
    def __init__(self, patch: LLMExtractedPatch):
        self._patch = patch

    def invoke(self, messages):
        return self._patch


class SpyChatModel:
    """模拟大模型并记录收到的全部消息内容，用于验证原始序列零外泄。"""

    def __init__(self, patch: LLMExtractedPatch = None, report_text: str = "模拟 LLM 客观报告：筛选完成。"):
        self.patch = patch or LLMExtractedPatch()
        self.report_text = report_text
        self.received_messages = []

    def with_structured_output(self, schema):
        return FakeStructuredInvoker(self.patch)

    def invoke(self, messages):
        self.received_messages.append(messages)
        return SimpleNamespace(content=self.report_text)


class AgentWorkflowTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="agent_graph_test_")
        self.out_root = Path(self.temp.name) / "results"
        self.out_root.mkdir(parents=True)
        self.demo_dir = PROJECT_ROOT / "demo"

    def tearDown(self):
        self.temp.cleanup()

    def test_parser_rule_fallback_and_validation_guardrails(self):
        base = PipelineConfig(
            run_name="test_parse",
            reference_fasta=str(self.demo_dir / "reference.fasta"),
            output_dir=str(self.out_root),
            db1_path=str(self.demo_dir / "targets"),
            db2_path=str(self.demo_dir / "background.fasta"),
            db3_path=str(self.demo_dir / "background.fasta"),
        )
        prompt = "按 300/100 bp 切窗，只找种内保守靶点，不排他，不设计引物，8 线程。"
        parsed, meta = parse_natural_language_request(prompt, base_config=base, env_root=self.out_root)
        self.assertIn(meta["mode"], {"rule_only", "llm", "rule_fallback"})
        self.assertEqual(parsed.window, 300)
        self.assertEqual(parsed.step, 100)
        self.assertEqual(parsed.threads, 8)
        self.assertEqual(parsed.db2_path, "")
        self.assertEqual(parsed.db3_path, "")
        self.assertFalse(parsed.run_primer_design)

        # 缺必填路径或 step > window 必须被前置校验拦截
        bad_cfg = PipelineConfig(run_name="bad run!", window=100, step=200)
        errs = validate_pipeline_config(bad_cfg, check_blast_tools=False)
        self.assertGreaterEqual(len(errs), 4)

    def test_full_demo_pipeline_and_privacy_boundary(self):
        spy = SpyChatModel(report_text="**1. 筛选统计**：初始 3 条，DB1 保留 2 条，DB3 保留 1 条，成功设计引物。")
        cfg = PipelineConfig(
            run_name="demo_full",
            species_name="Demo 教学菌",
            reference_fasta=str(self.demo_dir / "reference.fasta"),
            output_dir=str(self.out_root),
            window=500,
            step=500,
            db1_path=str(self.demo_dir / "targets"),
            db2_path="",
            db3_path=str(self.demo_dir / "background.fasta"),
            run_primer_design=True,
            pick_probe=True,
        )
        state = execute_pipeline(cfg, allow_demo_fallback=True, chat_model=spy, env_root=PROJECT_ROOT)
        summary = state["summary"]
        self.assertEqual(summary["stages"]["split"]["output_count"], 3)
        self.assertEqual(summary["stages"]["db1"]["output_count"], 2)
        self.assertEqual(summary["stages"]["db2"]["status"], "skipped")
        self.assertEqual(summary["stages"]["db3"]["output_count"], 1)
        self.assertEqual(summary["stages"]["primer"]["region_count"], 1)
        self.assertGreaterEqual(summary["stages"]["primer"]["output_count"], 1)

        run_dir = self.out_root / "demo_full"
        self.assertTrue((run_dir / "primers.csv").is_file())
        self.assertTrue((run_dir / "candidates.fasta").is_file())
        self.assertTrue((run_dir / "summary.json").is_file())
        self.assertTrue((run_dir / "report.md").is_file())

        # 严格防幻觉与隐私检查：发送给 ReportAgent 的消息中绝不能包含参考基因组原始序列或引物碱基串
        ref_seq = list(engine.fasta_records(self.demo_dir / "reference.fasta"))[0][1]
        first_primer = summary["top_primers"][0]["上游引物(5'-3')"]
        sent_blob = json.dumps(spy.received_messages, ensure_ascii=False)
        self.assertNotIn(ref_seq[:60], sent_blob)
        self.assertNotIn(first_primer, sent_blob)

    def test_conserved_only_mode_without_primer_design(self):
        cfg = PipelineConfig(
            run_name="conserved_only",
            reference_fasta=str(self.demo_dir / "reference.fasta"),
            output_dir=str(self.out_root),
            window=500,
            step=500,
            db1_path=str(self.demo_dir / "targets"),
            db2_path="",
            db3_path="",
            run_primer_design=False,
        )
        state = execute_pipeline(cfg, allow_demo_fallback=True, env_root=PROJECT_ROOT)
        summary = state["summary"]
        self.assertEqual(summary["stages"]["db1"]["output_count"], 2)
        self.assertEqual(summary["stages"]["primer"]["region_count"], 1)
        run_dir = self.out_root / "conserved_only"
        self.assertTrue((run_dir / "candidates.fasta").is_file())
        self.assertTrue((run_dir / "candidates_坐标.csv").is_file())
        self.assertFalse((run_dir / "primers.csv").exists())

    def test_zero_candidate_short_circuit_and_checkpoint_resume(self):
        # 用参考序列自身充当 DB2 排他库，必然触发 DB2 保留 0 条并自动短路跳过 DB3 与 Primer3
        cfg = PipelineConfig(
            run_name="zero_db2",
            reference_fasta=str(self.demo_dir / "reference.fasta"),
            output_dir=str(self.out_root),
            window=500,
            step=500,
            db1_path=str(self.demo_dir / "targets"),
            db2_path=str(self.demo_dir / "reference.fasta"),
            db3_path=str(self.demo_dir / "background.fasta"),
            run_primer_design=True,
        )
        state = execute_pipeline(cfg, allow_demo_fallback=True, env_root=PROJECT_ROOT)
        summary = state["summary"]
        self.assertEqual(summary["halt_reason"], "zero_candidates")
        self.assertEqual(summary["bottleneck_stage"], "db2")
        self.assertEqual(summary["stages"]["db2"]["output_count"], 0)
        self.assertEqual(summary["stages"]["db3"]["status"], "skipped")
        self.assertEqual(summary["stages"]["primer"]["status"], "skipped")
        self.assertTrue(Path(summary["checkpoint_fasta"]).is_file())

        # 从保存的 db1_common.fasta 断点续跑（换为真实 background.fasta 作为 DB2），验证无需重跑 Split 与 DB1
        resume_cfg = cfg.model_copy(update={
            "run_name": "zero_db2_resumed",
            "db2_path": str(self.demo_dir / "background.fasta"),
            "db3_path": "",
            "resume_from_stage": "db2",
            "resume_input_fasta": summary["checkpoint_fasta"],
        })
        resumed_state = execute_pipeline(resume_cfg, allow_demo_fallback=True, env_root=PROJECT_ROOT)
        r_sum = resumed_state["summary"]
        self.assertEqual(r_sum["stages"]["split"]["status"], "reused")
        self.assertEqual(r_sum["stages"]["db1"]["status"], "reused")
        self.assertEqual(r_sum["stages"]["db2"]["output_count"], 1)
        self.assertGreaterEqual(r_sum["stages"]["primer"]["output_count"], 1)

    def test_db3_compute_guard_pause_and_confirm_resume(self):
        # 设置 db3_max_input_guard=1，DB1 产出 2 条 > 1 条，应在进入 DB3 前自动安全暂停
        cfg = PipelineConfig(
            run_name="guard_pause",
            reference_fasta=str(self.demo_dir / "reference.fasta"),
            output_dir=str(self.out_root),
            window=500,
            step=500,
            db1_path=str(self.demo_dir / "targets"),
            db3_path=str(self.demo_dir / "background.fasta"),
            db3_max_input_guard=1,
            confirm_large_db3=False,
        )
        paused = execute_pipeline(cfg, allow_demo_fallback=True, env_root=PROJECT_ROOT)["summary"]
        self.assertEqual(paused["halt_reason"], "paused_db3_gate")
        self.assertEqual(paused["checkpoint_stage"], "db3")

        # 确认放行后从 DB3 断点续跑直至设计出引物
        cont_cfg = cfg.model_copy(update={
            "run_name": "guard_confirmed",
            "resume_from_stage": "db3",
            "resume_input_fasta": paused["checkpoint_fasta"],
            "confirm_large_db3": True,
        })
        done = execute_pipeline(cont_cfg, allow_demo_fallback=True, env_root=PROJECT_ROOT)["summary"]
        self.assertEqual(done["halt_reason"], "")
        self.assertEqual(done["stages"]["db3"]["output_count"], 1)
        self.assertGreaterEqual(done["stages"]["primer"]["output_count"], 1)

    def test_trace_logger_redacts_api_secret(self):
        fake_env = self.out_root / "env_dir"
        fake_env.mkdir()
        secret = "sk-super-secret-123456789"
        (fake_env / ".env").write_text(f"MODEL_API_KEY={secret}\nMODEL_NAME=deepseek-chat\n", encoding="utf-8")
        old_val = os.environ.pop("MODEL_API_KEY", None)
        try:
            trace_file = fake_env / "trace.jsonl"
            logger = TraceLogger(trace_file, env_root=fake_env)
            logger.log("test_event", {"leak_attempt": f"header={secret}"})
            text = trace_file.read_text(encoding="utf-8")
            self.assertNotIn(secret, text)
            self.assertIn("[REDACTED]", text)
        finally:
            if old_val is not None:
                os.environ["MODEL_API_KEY"] = old_val
            else:
                os.environ.pop("MODEL_API_KEY", None)


if __name__ == "__main__":
    unittest.main(verbosity=2)
