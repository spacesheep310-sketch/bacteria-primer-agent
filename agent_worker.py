"""独立后台进程入口：执行一次已确认参数的 LangGraph 多智能体靶标挖掘与引物设计工作流。"""
import json
import sys
from pathlib import Path

from agent_graph import execute_pipeline
from schemas import PipelineConfig


def main() -> int:
    if len(sys.argv) < 2:
        return 1
    job_file = Path(sys.argv[1]).resolve()
    if not job_file.is_file():
        return 1
    payload = json.loads(job_file.read_text(encoding="utf-8"))
    cfg = PipelineConfig(**payload["config"])
    allow_demo_fallback = bool(payload.get("allow_demo_fallback", False))
    try:
        execute_pipeline(cfg, allow_demo_fallback=allow_demo_fallback)
        return 0
    except Exception:
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
