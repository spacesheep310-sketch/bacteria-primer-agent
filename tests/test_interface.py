"""双标签页界面自动化验收测试：验证 Tab 1（AI 智能体一键分析）与 Tab 2（分步手动分析）均无异常且互不冲突。"""
import importlib.util
import shutil
import tempfile
import unittest
from pathlib import Path

import engine
from agent_graph import load_run_status

READY = importlib.util.find_spec("streamlit") is not None
BLAST = all(shutil.which(name) for name in ("makeblastdb", "blastn", "blastdbcmd"))
if READY:
    from streamlit.testing.v1 import AppTest


def button(app, label):
    return next(item for item in app.button if item.label == label)


def textbox(app, key):
    return next(item for item in app.text_input if item.key == key)


@unittest.skipUnless(READY, "需要 Streamlit")
class InterfaceTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="agent_ui_")
        self.root = Path(self.temp.name)
        source = Path(__file__).resolve().parents[1]
        for name in ("app.py", "ui.css", "engine.py", "worker.py", "schemas.py", "llm_client.py", "agent_graph.py", "agent_worker.py"):
            shutil.copyfile(source / name, self.root / name)
        shutil.copytree(source / "demo", self.root / "demo")

    def tearDown(self):
        self.temp.cleanup()

    def make_app(self):
        return AppTest.from_file(str(self.root / "app.py"), default_timeout=30).run()

    def wait_manual(self, app, kind):
        app.session_state["_processes"][-1].wait(timeout=30)
        state, task = app.session_state["task_" + kind]
        data = engine.load_job(Path(state), task)
        self.assertEqual(data["status"], "done", data["message"] + data["log"])
        if kind == "split":
            next(b for b in app.button if b.key == "refresh_split").click().run()
        else:
            app.run()
        self.assertEqual(len(app.exception), 0)
        return data["result"]

    def test_tab1_agent_demo_end_to_end(self):
        app = self.make_app()
        self.assertEqual(len(app.exception), 0)
        # 初始未填参考路径时，启动按钮必须处于禁用拦截状态
        self.assertTrue(button(app, "确认参数并启动分析").disabled)

        # 一键填入 Demo 示例后校验通过，按钮可点击
        button(app, "填入 Demo 示例").click().run()
        self.assertEqual(len(app.exception), 0)
        self.assertFalse(button(app, "确认参数并启动分析").disabled)

        # 测试自然语言增量修改参数
        prompt_area = next(t for t in app.text_area if t.key == "ag_prompt")
        prompt_area.set_value(prompt_area.value + " 产物 90-180 bp。").run()
        button(app, "解析为 JSON 参数").click().run()
        self.assertEqual(app.session_state["ag_config"]["product_min"], 90)
        self.assertEqual(app.session_state["ag_config"]["product_max"], 180)

        # 启动后台多智能体工作流并等待完成
        button(app, "确认参数并启动分析").click().run()
        self.assertEqual(len(app.exception), 0)
        app.session_state["_processes"][-1].wait(timeout=45)
        run_dir = Path(app.session_state["ag_active_run_dir"])
        status = load_run_status(run_dir)
        self.assertIsNotNone(status)
        self.assertEqual(status["status"], "done", str(status))

        button(app, "刷新后台进度").click().run()
        self.assertEqual(len(app.exception), 0)
        self.assertTrue((run_dir / "primers.csv").is_file())
        self.assertTrue((run_dir / "candidates.fasta").is_file())
        self.assertTrue((run_dir / "summary.json").is_file())
        self.assertTrue((run_dir / "report.md").is_file())

    def test_tab2_manual_four_nodes_preserved_without_conflict(self):
        app = self.make_app()
        self.assertEqual(len(app.exception), 0)
        self.assertEqual(len(app.get("form")), 4)

        policy_box = next(s for s in app.selectbox if s.key == "policy")
        policy_box.set_value(None).run()
        self.assertEqual(len(app.exception), 0)
        self.assertTrue(button(app, "开始比对并筛选").disabled)

        button(app, "填入示例路径").click().run()
        self.assertEqual(textbox(app, "split_input").value, str(self.root / "demo/reference.fasta"))
        self.assertEqual(next(i.value for i in app.number_input if i.key == "split_step"), 500)

        button(app, "切割参考序列").click().run()
        result = self.wait_manual(app, "split")
        self.assertEqual(result["output_count"], 3)
        button(app, "将这个 FASTA 填入节点 03").click().run()
        self.assertEqual(textbox(app, "compare_input").value, result["main"])

        textbox(app, "primer_input").set_value(result["main"])
        button(app, "开始设计引物与探针").click().run()
        primer_res = self.wait_manual(app, "primer")
        self.assertEqual(primer_res["input_count"], 3)
        self.assertEqual(primer_res["region_count"], 1)
        self.assertGreaterEqual(primer_res["output_count"], 1)

    @unittest.skipUnless(BLAST, "需要真实 BLAST+")
    def test_complete_real_button_flow_then_reuse_background(self):
        app = self.make_app()
        button(app, "填入示例路径").click().run()
        button(app, "切割参考序列").click().run()
        self.wait_manual(app, "split")
        button(app, "构建数据库").click().run()
        target = self.wait_manual(app, "build")
        button(app, "将这个数据库填入节点 03").click().run()
        self.assertEqual(textbox(app, "compare_db").value, target["main"])
        button(app, "开始比对并筛选").click().run()
        common = self.wait_manual(app, "compare")
        self.assertEqual(common["output_count"], 2)
        textbox(app, "build_input").set_value(str(self.root / "demo/background.fasta"))
        textbox(app, "build_name").set_value("background_db")
        button(app, "构建数据库").click().run()
        background = self.wait_manual(app, "build")
        button(app, "将这个数据库填入节点 03").click().run()
        self.assertEqual(textbox(app, "compare_db").value, background["main"])
        next(s for s in app.selectbox if s.key == "policy").set_value("保留无合格命中的片段").run()
        textbox(app, "compare_input").set_value(common["main"])
        textbox(app, "compare_name").set_value("specific.fasta")
        button(app, "开始比对并筛选").click().run()
        result = self.wait_manual(app, "compare")
        self.assertEqual(result["output_count"], 1)


if __name__ == "__main__":
    unittest.main(verbosity=2)
