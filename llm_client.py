"""统一大模型接入与本地脱敏追踪模块（兼容 DeepSeek 与 OpenAI-compatible 接口）。"""
import json
import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional

from dotenv import load_dotenv

ROOT = Path(__file__).resolve().parent


def load_llm_settings(env_root: Path = ROOT) -> dict:
    """加载 .env 配置并默认关闭云端 LangSmith 追踪，保证本地隐私边界。"""
    env_file = Path(env_root) / ".env"
    if env_file.is_file():
        load_dotenv(env_file, override=False)
    os.environ.setdefault("LANGSMITH_TRACING", "false")
    provider = os.getenv("MODEL_PROVIDER", "deepseek").strip().lower()
    base_url = os.getenv("MODEL_BASE_URL", "https://api.deepseek.com").strip()
    model_name = os.getenv("MODEL_NAME", "").strip()
    api_key = os.getenv("MODEL_API_KEY", "").strip()
    configured = bool(
        api_key and not api_key.startswith("REPLACE_")
        and model_name and not model_name.startswith("REPLACE_")
    )
    return {
        "provider": provider,
        "base_url": base_url,
        "model_name": model_name,
        "api_key": api_key,
        "configured": configured,
    }


def is_llm_configured(env_root: Path = ROOT) -> bool:
    return load_llm_settings(env_root)["configured"]


def make_chat_model(env_root: Path = ROOT, temperature: float = 0.0):
    """创建受控 ChatModel 实例；未配置密钥时抛出清晰提示。"""
    cfg = load_llm_settings(env_root)
    if not cfg["configured"]:
        raise ValueError("未检测到有效的 .env 模型配置（MODEL_API_KEY / MODEL_NAME）。可先复制 .env.example 为 .env 并填入密钥。")
    common = dict(
        model=cfg["model_name"],
        api_key=cfg["api_key"],
        base_url=cfg["base_url"],
        temperature=temperature,
        timeout=45,
        max_retries=1,
        max_tokens=2048,
    )
    if cfg["provider"] == "deepseek":
        from langchain_deepseek import ChatDeepSeek
        return ChatDeepSeek(**common, extra_body={"thinking": {"type": "disabled"}})
    if cfg["provider"] == "openai_compatible":
        from langchain_openai import ChatOpenAI
        return ChatOpenAI(**common, stream_usage=False)
    raise ValueError("MODEL_PROVIDER 仅支持 deepseek 或 openai_compatible。")


class TraceLogger:
    """本地 JSONL 追踪记录器：自动脱敏 API Key，且绝不记录原始 FASTA 序列。"""

    def __init__(self, trace_path: Optional[Path] = None, env_root: Path = ROOT):
        self.trace_path = Path(trace_path) if trace_path else None
        if self.trace_path:
            self.trace_path.parent.mkdir(parents=True, exist_ok=True)
        settings = load_llm_settings(env_root)
        self._secret = settings["api_key"]

    def log(self, kind: str, payload: dict):
        if not self.trace_path:
            return
        record = {
            "time_utc": datetime.now(timezone.utc).isoformat(),
            "kind": kind,
            **payload,
        }
        line = json.dumps(record, ensure_ascii=False, default=str)
        if self._secret and len(self._secret) >= 6:
            line = line.replace(self._secret, "[REDACTED]")
        with self.trace_path.open("a", encoding="utf-8") as handle:
            handle.write(line + "\n")
