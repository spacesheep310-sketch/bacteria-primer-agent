"""基于 LangGraph StateGraph 的特异性靶标挖掘与引物设计多智能体编排核心。

架构分工（严格防幻觉与本地隐私保护）：
1. ParserAgent（入口）：将用户自然语言解析为结构化 JSON 参数（PipelineConfig），不读取任何序列文件；
2. 确定性计算图（StateGraph）：
   split_node -> db1_node -> db2_node -> db3_node -> primer_node -> report_node
   内置零候选条件短路、DB3 大数量片段算力保护闸门、断点续跑与 Primer3 Top-K 优选截断；
3. ReportAgent（出口）：仅读取脱敏数值摘要 summary_for_llm（不含任何原始序列或引物碱基串），输出中文客观评估或瓶颈调参诊断。
"""
import csv
import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Callable, Literal, Optional
from typing_extensions import TypedDict

from langgraph.graph import END, START, StateGraph

import engine
from llm_client import ROOT, TraceLogger, is_llm_configured, make_chat_model
from schemas import (
    LLMExtractedPatch,
    PipelineConfig,
    normalize_config_paths,
)

PARSER_SYSTEM_PROMPT = """你是细菌特异性靶标挖掘与 qPCR 引物设计平台的参数解析智能体（ParserAgent）。
你的唯一职责是：从用户的中文或英文自然语言描述中提取明确提及的参数，填充到结构化字段中。
严格规则：
1. 只提取用户在文本中明确提及的路径、数值或开关；用户未提及的字段必须保持 null（None），绝不能自行臆测路径或篡改未提及的默认值。
2. 若用户明确表示“不做近缘排他 / 跳过 DB2”，将 db2_path 设为 "SKIP"；明确表示“不做背景排他 / 跳过 DB3”，将 db3_path 设为 "SKIP"；明确表示“不排他 / 只找种内保守”，将 db2_path 和 db3_path 均设为 "SKIP"。
3. 若用户明确表示“不设计引物 / 只找保守靶点 / 仅合并靶标”，将 run_primer_design 设为 false。
4. 若用户明确表示“不要探针 / 仅常规引物 / SYBR”，将 pick_probe 设为 false；提及“TaqMan / 探针”则 pick_probe 设为 true。
5. 常见简写识别：如“500/100 bp 切窗”代表 window=500, step=100；“产物 80-180 bp”代表 product_min=80, product_max=180。
"""

REPORT_SYSTEM_PROMPT = """你是分子诊断与生物信息学客观评估智能体（ReportAgent）。
你将收到一份本地确定性生信流水线运行完毕后的脱敏统计摘要 JSON（仅含各阶段真实计数、耗时、参数阈值、候选区域坐标长度及引物热力学数值，不含任何原始 DNA 序列）。
请严格依据该 JSON 用中文撰写简洁、客观、专业的评估报告（3-4 个要点段落，使用清晰的 Markdown 小标题或加粗编号）：

严格防幻觉准则：
1. 报告中引用的所有片段数、保留率、靶标数、引物组数、产物长度、Tm、GC% 必须 100% 来自输入 JSON，严禁编造任何未提供的数字、序列、基因功能注释、Ct 值或最低检测限（LOD）。
2. 若 JSON 显示某阶段保留数为 0（halt_reason == "zero_candidates"）或引物组数为 0：
   - 必须明确指出这属于当前阈值下的真实零候选结果，而非软件程序故障；
   - 结合 diagnostics 中的真实剔除统计（如局部短命中占比、低覆盖率占比、高频命中编号）定位瓶颈原因，并给出 2-3 条具体、可操作的调参或断点续跑建议。
3. 若 JSON 显示 halt_reason == "paused_db3_gate"：
   - 说明系统因待比对片段数超出 DB3 算力保护阈值而自动安全暂停，已完成结果均已落盘，提示用户可选择确认放行后台执行或先收紧前序阈值。
4. 若正常产出候选靶标或引物：
   - 客观评述筛选漏斗收敛情况与首选候选靶标/引物组的热力学匹配度（如上下游引物 Tm 差值、探针与引物 Tm 梯度、产物长度）；
   - 若 blast_backend 为 "python_demo_fallback_no_blastn"，必须如实注明本次比对为本机无 BLAST+ 环境下的教学示例模拟比对；
   - 结尾必须声明：上述指标均为基于本地数据库的计算筛查与 Primer3 理论预测结果，正式应用前须经湿实验（扩增效率、特异性及真实样本）验证。
"""


class PipelineState(TypedDict, total=False):
    config: dict
    run_dir: str
    allow_demo_fallback: bool
    blast_backend: str
    current_fasta: str
    current_count: int
    stages: dict
    halt_reason: str
    bottleneck_stage: str
    checkpoint_stage: str
    checkpoint_fasta: str
    deliverables: list
    primer_preview: list
    region_preview: list
    summary: dict
    report_markdown: str
    error_message: str


# ==================== 1. 入口 ParserAgent（LLM + 规则兜底） ====================

def _rule_extract_patch(prompt: str) -> LLMExtractedPatch:
    """离线或无 API Key 时的确定性正则语义提取器，也可作为 LLM 提取前的精确数值兜底。"""
    text = prompt.strip()
    patch_data: dict = {}

    # 切窗 500/100 bp 或 窗口 500 步长 100
    m_slash = re.search(r"(\d{2,5})\s*/\s*(\d{1,5})\s*bp", text, re.IGNORECASE)
    if m_slash:
        patch_data["window"] = int(m_slash.group(1))
        patch_data["step"] = int(m_slash.group(2))
    m_win = re.search(r"(?:窗口|切割长度|window)\s*[:：为=]?\s*(\d{2,5})", text, re.IGNORECASE)
    if m_win:
        patch_data["window"] = int(m_win.group(1))
    m_step = re.search(r"(?:步长|step)\s*[:：为=]?\s*(\d{1,5})", text, re.IGNORECASE)
    if m_step:
        patch_data["step"] = int(m_step.group(1))

    # 产物长度 80-200 bp
    m_prod = re.search(r"(?:产物|扩增子)(?:长度)?\s*[:：为=]?\s*(\d{2,4})\s*[-–~至到]\s*(\d{2,4})", text)
    if m_prod:
        patch_data["product_min"] = int(m_prod.group(1))
        patch_data["product_max"] = int(m_prod.group(2))

    # 引物长度 18-25 bp
    m_psize = re.search(r"引物长度\s*[:：为=]?\s*(\d{2})\s*[-–~至到]\s*(\d{2})", text)
    if m_psize:
        patch_data["primer_min_size"] = int(m_psize.group(1))
        patch_data["primer_max_size"] = int(m_psize.group(2))

    # 引物 Tm / 探针 Tm / GC
    m_tm = re.search(r"引物\s*Tm\s*[:：为=]?\s*(\d{2}(?:\.\d+)?)\s*[-–~至到]\s*(\d{2}(?:\.\d+)?)", text, re.IGNORECASE)
    if m_tm:
        patch_data["tm_min"] = float(m_tm.group(1))
        patch_data["tm_max"] = float(m_tm.group(2))
    m_ptm = re.search(r"探针\s*Tm\s*[:：为=]?\s*(\d{2}(?:\.\d+)?)\s*[-–~至到]\s*(\d{2}(?:\.\d+)?)", text, re.IGNORECASE)
    if m_ptm:
        patch_data["probe_tm_min"] = float(m_ptm.group(1))
        patch_data["probe_tm_max"] = float(m_ptm.group(2))
    m_gc = re.search(r"GC(?:含量)?\s*[:：为=]?\s*(\d{2}(?:\.\d+)?)\s*%?\s*[-–~至到]\s*(\d{2}(?:\.\d+)?)", text, re.IGNORECASE)
    if m_gc:
        patch_data["gc_min"] = float(m_gc.group(1))
        patch_data["gc_max"] = float(m_gc.group(2))

    # 线程数
    m_th = re.search(r"(?:线程(?:数)?\s*[:：为=]?\s*(\d{1,3})|(\d{1,3})\s*线程)", text)
    if m_th:
        patch_data["threads"] = int(m_th.group(1) or m_th.group(2))

    # 开关意图识别
    if any(k in text for k in ("不设计引物", "不要引物", "不做引物", "仅找保守", "只找保守", "只找靶点", "仅合并")):
        patch_data["run_primer_design"] = False
    elif any(k in text for k in ("设计引物", "设计 TaqMan", "引物探针", "设计 qPCR")):
        patch_data["run_primer_design"] = True

    if any(k in text for k in ("不要探针", "不设计探针", "无探针", "SYBR")):
        patch_data["pick_probe"] = False
    elif any(k in text for k in ("TaqMan", "taqman", "探针")):
        patch_data["pick_probe"] = True

    if any(k in text for k in ("不排他", "不做排他", "仅找种内保守", "只做 DB1", "只做种内保守")):
        patch_data["db2_path"] = "SKIP"
        patch_data["db3_path"] = "SKIP"
    else:
        if any(k in text for k in ("跳过 DB2", "不做近缘", "无近缘")):
            patch_data["db2_path"] = "SKIP"
        if any(k in text for k in ("跳过 DB3", "不做背景", "无背景")):
            patch_data["db3_path"] = "SKIP"

    # 常见物种名识别
    for sp in ("假结核耶尔森菌", "多杀性巴氏杆菌", "支气管鲍特菌", "Demo"):
        if sp.lower() in text.lower():
            patch_data.setdefault("species_name", sp)
            break

    # 路径提取（匹配显式标签后的路径，如 参考.../path 或 ./demo/...）
    path_token = r"([A-Za-z]:[\\/][^\s，,；;\"'）)]+|\.{0,2}/[^\s，,；;\"'）)]+)"
    patterns = [
        ("reference_fasta", rf"(?:参考(?:基因组|序列|株)?|对)\s*{path_token}"),
        ("db1_path", rf"(?:DB1|种内(?:库|数据库)?|经)\s*{path_token}"),
        ("db2_path", rf"(?:DB2|近缘(?:库|数据库)?)\s*{path_token}"),
        ("db3_path", rf"(?:DB3|背景(?:库|数据库)?|再用)\s*{path_token}"),
        ("output_dir", rf"(?:输出(?:到|目录|至)?)\s*{path_token}"),
    ]
    for field_name, pat in patterns:
        if field_name in patch_data and patch_data[field_name] == "SKIP":
            continue
        m = re.search(pat, text, re.IGNORECASE)
        if m:
            candidate = m.group(1).rstrip("。.,，；;")
            # 防止 reference_fasta 误抓到 db 路径
            if field_name == "reference_fasta" and not any(
                candidate.lower().endswith(ext) for ext in (".fa", ".fna", ".fasta")
            ):
                continue
            patch_data[field_name] = candidate

    return LLMExtractedPatch(**patch_data)


def apply_patch_to_config(base: PipelineConfig, patch: LLMExtractedPatch, base_dir: Path = ROOT) -> PipelineConfig:
    data = base.model_dump()
    p = patch.model_dump(exclude_none=True)

    direct_keys = (
        "run_name", "species_name", "reference_fasta", "output_dir",
        "window", "step", "threads", "export_evidence", "db3_max_input_guard",
        "merge_overlaps", "run_primer_design", "pick_probe", "max_primer_targets",
        "product_min", "product_max", "primer_min_size", "primer_max_size",
        "tm_min", "tm_max", "gc_min", "gc_max", "probe_tm_min", "probe_tm_max", "num_return",
    )
    for k in direct_keys:
        if k in p:
            data[k] = p[k]

    for stage in ("db1", "db2", "db3"):
        path_key = f"{stage}_path"
        if path_key in p:
            val = str(p[path_key]).strip()
            data[path_key] = "" if val.upper() == "SKIP" else val
        params_dict = dict(data[f"{stage}_params"])
        for sub in ("identity", "coverage", "min_length", "evalue", "exclude_plasmid"):
            flat_key = f"{stage}_{sub}"
            if flat_key in p:
                params_dict[sub] = p[flat_key]
        data[f"{stage}_params"] = params_dict

    merged = PipelineConfig(**data)
    return normalize_config_paths(merged, base_dir=base_dir)


def parse_natural_language_request(
    prompt: str,
    base_config: Optional[PipelineConfig] = None,
    env_root: Path = ROOT,
    chat_model=None,
    trace_logger: Optional[TraceLogger] = None,
) -> tuple[PipelineConfig, dict]:
    """调用 ParserAgent 提取 JSON 参数配置；若未配置 API 密钥则自动使用本地规则解析兜底。"""
    current = base_config or PipelineConfig()
    if not prompt or not prompt.strip():
        return normalize_config_paths(current, base_dir=env_root), {
            "mode": "unchanged",
            "message": "输入指令为空，保持当前参数配置。",
        }

    if trace_logger:
        trace_logger.log("parser_start", {"prompt_length": len(prompt)})

    model = chat_model
    if model is None and is_llm_configured(env_root):
        try:
            model = make_chat_model(env_root, temperature=0.0)
        except Exception:
            model = None

    if model is not None:
        try:
            structured = model.with_structured_output(LLMExtractedPatch)
            patch = structured.invoke([
                {"role": "system", "content": PARSER_SYSTEM_PROMPT},
                {"role": "user", "content": prompt.strip()},
            ])
            if isinstance(patch, dict):
                patch = LLMExtractedPatch(**patch)
            updated = apply_patch_to_config(current, patch, base_dir=env_root)
            if trace_logger:
                trace_logger.log("parser_done", {"mode": "llm", "extracted": patch.model_dump(exclude_none=True)})
            return updated, {
                "mode": "llm",
                "message": "已通过大模型 ParserAgent 提取并更新 JSON 参数，请人工核对后启动。",
            }
        except Exception as exc:
            if trace_logger:
                trace_logger.log("parser_fallback", {"error_type": type(exc).__name__})
            rule_patch = _rule_extract_patch(prompt)
            updated = apply_patch_to_config(current, rule_patch, base_dir=env_root)
            return updated, {
                "mode": "rule_fallback",
                "message": f"大模型接口暂不可用（{type(exc).__name__}），已使用本地规则引擎提取参数，请核对右侧 JSON。",
            }

    rule_patch = _rule_extract_patch(prompt)
    updated = apply_patch_to_config(current, rule_patch, base_dir=env_root)
    if trace_logger:
        trace_logger.log("parser_done", {"mode": "rule_only", "extracted": rule_patch.model_dump(exclude_none=True)})
    return updated, {
        "mode": "rule_only",
        "message": "当前未配置 .env 大模型密钥，已通过本地规则解析器提取参数（配置 .env 后自动启用 LLM 解析）。",
    }


# ==================== 2. 本地无 BLAST+ 环境下的 Demo 教学回退执行器 ====================

def _count_fasta_records(path: str) -> int:
    p = Path(path)
    if not p.is_file() or p.stat().st_size == 0:
        return 0
    return sum(1 for _ in engine.fasta_records(p))


def _demo_python_compare(config: dict, run_dir: Path) -> dict:
    """仅在本机未安装 BLAST+ 且用户显式允许 Demo 教学模拟时启用（严禁用于大体积真实数据库）。"""
    db_src = Path(config["db_raw_source"])
    if db_src.is_file():
        fa_files = [db_src]
    elif db_src.is_dir():
        fa_files = sorted(f for f in db_src.rglob("*") if f.is_file() and f.suffix.lower() in engine.FASTA_EXT)
    else:
        raise ValueError(f"本机未安装 BLAST+，教学模拟模式仅支持直接读取小体积 FASTA 文件或目录：{db_src}")

    total_bytes = sum(f.stat().st_size for f in fa_files)
    if total_bytes > 500_000:
        raise ValueError("本机未安装 BLAST+，且数据库超过教学示例体积上限（500 KB）。请在安装 BLAST+ 的 Linux 环境中运行真实数据。")

    genomes: list[list[tuple[str, str]]] = []
    for gf in fa_files:
        recs = []
        for hdr, seq in engine.fasta_records(gf):
            if config.get("exclude_plasmid") and "plasmid" in hdr.lower():
                continue
            recs.append((hdr.split()[0], seq.upper()))
        if recs:
            genomes.append(recs)

    def best_local_hit(qseq: str, sseq: str, min_len: int):
        # 精确子串快速路径 + 滑窗等长近似比对（满足教学 Demo 序列验证）
        if qseq in sseq:
            return 100.0, 100.0, len(qseq), 0.0
        qlen = len(qseq)
        check_len = max(min_len, min(qlen, 100))
        if len(sseq) < check_len:
            return None
        for step_pos in range(0, qlen - check_len + 1, max(1, check_len // 2)):
            sub = qseq[step_pos:step_pos + check_len]
            if sub in sseq:
                cov = 100.0 * check_len / qlen
                return 100.0, cov, check_len, 1e-50
        return None

    target_path = Path(run_dir) / config["name"]
    details_path = Path(run_dir) / f"{target_path.stem}_筛选明细.csv"
    columns = ["序列编号", "序列长度", "合格命中数", "命中基因组数", "保留", "说明",
               "首个命中编号", "一致性百分比", "覆盖率百分比", "比对长度", "E-value"]

    total, kept = 0, 0
    short_lt250, low_cov_lt50, mod_id_lt90, high_full = 0, 0, 0, 0
    subj_counter: dict[str, int] = {}
    preview = []

    with target_path.open("x", encoding="utf-8") as out_fa, \
            details_path.open("x", encoding="utf-8-sig", newline="") as csv_f:
        writer = csv.DictWriter(csv_f, fieldnames=columns)
        writer.writeheader()
        for header, sequence in engine.query_records(config["input"]):
            total += 1
            qseq = sequence.upper()
            hits = 0
            hit_genomes = 0
            first_hit = None
            for g_idx, grecs in enumerate(genomes, 1):
                g_matched = False
                for shdr, sseq in grecs:
                    res = best_local_hit(qseq, sseq, config["min_length"])
                    if res is None:
                        continue
                    ident, cov, alen, ev = res
                    if (ident >= config["identity"] and cov >= config["coverage"]
                            and alen >= config["min_length"] and ev <= config["evalue"]):
                        hits += 1
                        g_matched = True
                        if first_hit is None:
                            first_hit = (f"demo_g{g_idx}_{shdr}", ident, cov, alen, ev)
                if g_matched:
                    hit_genomes += 1

            policy = config["policy"]
            if policy == "absent":
                keep = hits == 0
            elif policy == "common":
                keep = hit_genomes == len(genomes) and len(genomes) > 0
            else:
                keep = hits > 0

            if not keep and policy == "absent" and first_hit:
                subj, ident, cov, alen, _ = first_hit
                subj_counter[subj] = subj_counter.get(subj, 0) + 1
                if alen < 250:
                    short_lt250 += 1
                if cov < 50.0:
                    low_cov_lt50 += 1
                if ident < 90.0:
                    mod_id_lt90 += 1
                if ident >= 95.0 and cov >= 80.0:
                    high_full += 1

            desc = f"{hit_genomes}/{len(genomes)} 份基因组支持" if policy == "common" else (
                "无合格命中" if hits == 0 else "存在合格命中"
            )
            row = dict(zip(columns, [
                header.split()[0], len(qseq), hits, hit_genomes if policy == "common" else None,
                "是" if keep else "否", desc,
                first_hit[0] if first_hit else "",
                round(first_hit[1], 4) if first_hit else None,
                round(first_hit[2], 4) if first_hit else None,
                first_hit[3] if first_hit else None,
                first_hit[4] if first_hit else None,
            ]))
            writer.writerow(row)
            if len(preview) < 200:
                preview.append(row)
            if keep:
                out_fa.write(f">{header}\n{sequence}\n")
                kept += 1

    files = [str(target_path)]
    if config.get("export_csv"):
        files.append(str(details_path))
    else:
        details_path.unlink(missing_ok=True)

    diagnostics = {}
    if config["policy"] == "absent" and total > 0:
        top_s = sorted(subj_counter.items(), key=lambda x: -x[1])[:5]
        diagnostics = {
            "rejected_total": total - kept,
            "short_alignment_lt250": short_lt250,
            "low_coverage_lt50": low_cov_lt50,
            "moderate_identity_lt90": mod_id_lt90,
            "high_full_hit_ge95_cov80": high_full,
            "top_subjects": [{"subject": k, "count": v} for k, v in top_s],
        }

    return {
        "input_count": total,
        "output_count": kept,
        "rejected_count": total - kept,
        "main": str(target_path),
        "files": files,
        "preview": preview,
        "policy": config["policy"],
        "fast_exclusion": False,
        "diagnostics": diagnostics,
    }


def default_engine_runner(kind: str, config: dict) -> dict:
    """同步调用底层 engine.py 的确定性任务接口（submit + execute + load_job）。"""
    state, task_id = engine.submit(dict(config, kind=kind))
    code = engine.execute(state, task_id)
    record = engine.load_job(state, task_id)
    if code != 0 or record["status"] != "done":
        detail = (record.get("message") or "节点执行失败")
        if record.get("log"):
            detail += "\n" + record["log"][-1200:]
        raise RuntimeError(detail)
    return record["result"]


# ==================== 3. 状态落盘与出口 ReportAgent ====================

def _write_status(run_dir: Path, payload: dict):
    meta_dir = run_dir / ".agent_meta"
    meta_dir.mkdir(parents=True, exist_ok=True)
    tmp = meta_dir / "status.json.tmp"
    target = meta_dir / "status.json"
    tmp.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    tmp.replace(target)


def load_run_status(run_dir: Path) -> Optional[dict]:
    p = Path(run_dir) / ".agent_meta" / "status.json"
    if not p.is_file():
        return None
    return json.loads(p.read_text(encoding="utf-8"))


def _build_sanitized_llm_summary(summary: dict) -> dict:
    """构造传给 ReportAgent 的严格脱敏摘要：剔除一切本地绝对路径及引物/探针核苷酸碱基串。"""
    top_primers_clean = []
    for row in summary.get("top_primers", [])[:5]:
        if row.get("设计状态") != "成功":
            continue
        top_primers_clean.append({
            "target_id": row.get("靶标编号"),
            "start": row.get("起始坐标"),
            "end": row.get("终止坐标"),
            "target_length_bp": row.get("靶标长度(bp)"),
            "merged_windows": row.get("合并窗口数"),
            "rank": row.get("引物组序号"),
            "left_tm": row.get("上游Tm(℃)"),
            "left_gc": row.get("上游GC(%)"),
            "right_tm": row.get("下游Tm(℃)"),
            "right_gc": row.get("下游GC(%)"),
            "has_probe": bool(row.get("TaqMan探针(5'-3')")),
            "probe_tm": row.get("探针Tm(℃)"),
            "probe_gc": row.get("探针GC(%)"),
            "product_size_bp": row.get("产物长度(bp)"),
            "penalty": row.get("惩罚值"),
        })

    top_regions_clean = []
    for reg in summary.get("top_regions", [])[:5]:
        top_regions_clean.append({
            "target_id": reg.get("靶标编号"),
            "start": reg.get("起始坐标"),
            "end": reg.get("终止坐标"),
            "target_length_bp": reg.get("靶标长度(bp)"),
            "merged_windows": reg.get("合并窗口数"),
            "gc_percent": reg.get("GC含量(%)"),
        })

    stages_clean = {}
    for k, v in summary.get("stages", {}).items():
        stages_clean[k] = {
            "status": v.get("status"),
            "elapsed_sec": v.get("elapsed_sec"),
            "input_count": v.get("input_count"),
            "output_count": v.get("output_count"),
            "note": v.get("note"),
            "diagnostics": v.get("diagnostics") or {},
        }

    return {
        "species_name": summary.get("species_name") or "未指定物种名",
        "blast_backend": summary.get("blast_backend", "blast+"),
        "halt_reason": summary.get("halt_reason", ""),
        "bottleneck_stage": summary.get("bottleneck_stage", ""),
        "parameters": summary.get("parameters", {}),
        "stages": stages_clean,
        "top_regions_metrics": top_regions_clean,
        "top_primers_metrics": top_primers_clean,
    }


def build_deterministic_report(summary: dict) -> str:
    """离线无大模型或接口异常时的确定性客观评估报告生成器（数据 100% 源自 summary.json）。"""
    stages = summary.get("stages", {})
    halt = summary.get("halt_reason", "")
    bneck = summary.get("bottleneck_stage", "")
    backend = summary.get("blast_backend", "blast+")
    lines = []

    if backend == "python_demo_fallback_no_blastn":
        lines.append("> **数据模式说明**：当前运行环境未检测到本地 BLAST+，本次比对采用内置教学示例模拟引擎完成（仅限小体积 Demo 教学验证；Linux 正式分析自动调用 BLAST+）。\n")

    # 1. 漏斗统计
    s_split = stages.get("split", {})
    s_db1 = stages.get("db1", {})
    s_db2 = stages.get("db2", {})
    s_db3 = stages.get("db3", {})
    s_pri = stages.get("primer", {})

    funnel_parts = []
    if s_split.get("status") == "done":
        funnel_parts.append(f"参考基因组滑窗切分产生 **{s_split.get('output_count', 0)}** 条片段")
    elif s_split.get("status") == "reused":
        funnel_parts.append(f"从已保存断点直接载入 **{s_split.get('output_count', 0)}** 条中间片段")

    for code, label in (("db1", "DB1 种内保守筛选"), ("db2", "DB2 近缘排他筛选"), ("db3", "DB3 背景严筛")):
        st = stages.get(code, {})
        if st.get("status") == "done":
            funnel_parts.append(f"经 {label} 保留 **{st.get('output_count', 0)}** 条")
        elif st.get("status") == "reused":
            funnel_parts.append(f"{label} 已复用前序断点结果")

    lines.append("**1. 筛选流程客观统计**\n" + "，".join(funnel_parts) + "。")

    # 2. 分支情况解读
    if halt == "paused_db3_gate":
        cnt = summary.get("current_count", 0)
        guard = summary.get("parameters", {}).get("db3_max_input_guard", 3000)
        lines.append(
            f"**2. 算力保护闸门暂停说明**\n"
            f"当前待进入 DB3 背景全库比对的片段数为 **{cnt}** 条，超过设定的保护上限（{guard} 条）。"
            f"前序结果已完整保存在任务目录中。您可选择点击界面上方按钮**确认放行继续后台运行 DB3**，或先适度收紧 DB1/DB2 阈值从当前断点重筛。"
        )
        return "\n\n".join(lines)

    if halt == "zero_candidates":
        stage_names = {"db1": "DB1 种内保守筛选", "db2": "DB2 近缘排他筛选", "db3": "DB3 背景严筛"}
        b_label = stage_names.get(bneck, bneck)
        diag = stages.get(bneck, {}).get("diagnostics") or {}
        diag_text = ""
        if diag.get("rejected_total", 0) > 0:
            rt = diag["rejected_total"]
            short_n = diag.get("short_alignment_lt250", 0)
            low_cov = diag.get("low_coverage_lt50", 0)
            mod_id = diag.get("moderate_identity_lt90", 0)
            diag_text = (
                f" 剔除明细统计显示：共剔除 {rt} 条片段，其中比对长度 < 250 bp 的局部短命中占 **{short_n} 条（{round(100*short_n/rt, 1)}%）**，"
                f"单次覆盖率 < 50% 的占 **{low_cov} 条（{round(100*low_cov/rt, 1)}%）**，一致性 < 90% 的占 **{mod_id} 条**。"
            )
        lines.append(
            f"**2. 零候选瓶颈定位（非程序故障）**\n"
            f"流水线在 **{b_label}** 阶段保留片段归零，已通过条件边自动跳过下游步骤。{diag_text}"
        )
        if bneck in {"db2", "db3"}:
            lines.append(
                "**3. 调参建议**\n"
                "① 若局部短命中占比较高，说明 500 bp 窗口因局部边缘同源被整条剔除，建议将排他最低单次覆盖率调至 **50%**（或最小比对长度调至 **200–250 bp**），并直接从本层断点续跑；"
                "② 或将切窗长度缩小至 **250–300 bp**；③ 若全部为 ≥95% 全长命中，请核查排他库中是否混入目标种或超近缘克隆株。"
            )
        else:
            lines.append(
                "**3. 调参建议**\n"
                "DB1 种内共同保守要求每份目标基因组均命中（默认 99%/99%）。请核查种内库中是否混入组装残缺草图或错标菌株，或适度将 DB1 一致性/覆盖率下调至 **95%–97%** 后重试。"
            )
        return "\n\n".join(lines)

    # 已到达合并/引物节点
    reg_cnt = s_pri.get("region_count", 0)
    if not summary.get("parameters", {}).get("run_primer_design", True):
        lines.append(
            f"**2. 候选靶标区域合并结果**\n"
            f"本次任务按设置未运行 Primer3 引物设计，已将筛余片段按坐标合并为 **{reg_cnt}** 个连续候选靶标区域，并导出 `candidates.fasta` 与 `candidates_坐标.csv`。"
        )
        lines.append(
            "**3. 科学边界声明**\n"
            "当前导出的候选区域为本地序列比对筛查结果；若跳过排他库，则仅代表种内保守区而尚不能证明物种特异性，后续可继续送入排他筛选或引物设计。"
        )
        return "\n\n".join(lines)

    pair_cnt = s_pri.get("output_count", 0)
    succ_reg = s_pri.get("success_regions", 0)
    overflow = s_pri.get("skipped_overflow_regions", 0)
    if pair_cnt == 0:
        lines.append(
            f"**2. 引物设计瓶颈诊断**\n"
            f"筛余片段已合并为 **{reg_cnt}** 个候选区域，但在当前 Primer3 热力学约束下未找到合格引物组（产出 0 组）。"
            f"建议适度放宽产物长度范围（如 70–250 bp）、引物 Tm 范围（如 56–63 ℃）或 GC 范围（35%–65%），直接从 `primer` 阶段断点重跑。"
        )
        return "\n\n".join(lines)

    top_p = [r for r in summary.get("top_primers", []) if r.get("设计状态") == "成功"]
    best = top_p[0] if top_p else {}
    overflow_note = f"（因合并区域较多，已按窗口支持度与 GC 适中度自动优选前 {s_pri.get('evaluated_regions')} 个靶标设计引物，全量 {reg_cnt} 个区域均保存在 `candidates.fasta`）" if overflow > 0 else ""
    best_note = ""
    if best:
        probe_part = f"，TaqMan 探针 Tm 为 {best.get('探针Tm(℃)')} ℃" if best.get("TaqMan探针(5'-3')") else ""
        best_note = (
            f" 其中首选组合 `{best.get('靶标编号')} (#1)` 扩增产物长 **{best.get('产物长度(bp)')} bp**，"
            f"上下游引物 Tm 分别为 {best.get('上游Tm(℃)')} ℃ / {best.get('下游Tm(℃)')} ℃"
            f"{probe_part}，热力学参数符合 qPCR 设计规范。"
        )
    lines.append(
        f"**2. 候选区域合并与引物探针评估**\n"
        f"筛余片段合并得到 **{reg_cnt}** 个连续靶标区域{overflow_note}，其中 **{succ_reg}** 个区域成功设计出共 **{pair_cnt}** 组候选引物。{best_note}"
    )
    lines.append(
        "**3. 科学边界声明**\n"
        "以上结果均基于本地基因组数据库的确定性比对及 Primer3 理论热力学模型计算，不能替代引物扩增效率、检测灵敏度（LOD）及临床/实验动物样本湿实验验证；正式合成前建议辅以 Primer-BLAST 复核。"
    )
    return "\n\n".join(lines)


# ==================== 4. 构建 LangGraph StateGraph ====================

def build_pipeline_graph(
    engine_runner: Callable[[str, dict], dict] = default_engine_runner,
    chat_model=None,
    env_root: Path = ROOT,
    trace_logger: Optional[TraceLogger] = None,
):
    """构建并编译 6 节点 LangGraph 多智能体工作流。"""
    has_real_blast = all(shutil.which(t) is not None for t in ("blastn", "makeblastdb", "blastdbcmd"))

    def _persist_progress(state: PipelineState, active_node: str, overall_status: str = "running"):
        run_dir = Path(state["run_dir"])
        _write_status(run_dir, {
            "status": overall_status,
            "active_node": active_node,
            "updated_at": time.time(),
            "run_dir": str(run_dir),
            "blast_backend": state.get("blast_backend", "blast+"),
            "current_count": state.get("current_count", 0),
            "halt_reason": state.get("halt_reason", ""),
            "bottleneck_stage": state.get("bottleneck_stage", ""),
            "checkpoint_stage": state.get("checkpoint_stage", ""),
            "checkpoint_fasta": state.get("checkpoint_fasta", ""),
            "stages": state.get("stages", {}),
        })

    def _prepare_blast_db(raw_path: str, db_alias: str, exclude_plasmid: bool, run_dir: Path) -> str:
        if engine.has_blast_db_files(raw_path):
            return str(Path(raw_path).expanduser().resolve())
        db_dir = run_dir / "databases"
        db_dir.mkdir(parents=True, exist_ok=True)
        existing_prefix = db_dir / db_alias
        if engine.has_blast_db_files(existing_prefix):
            return str(existing_prefix.resolve())
        res = engine_runner("build", {
            "input": raw_path,
            "output": str(db_dir),
            "name": db_alias,
            "exclude_plasmid": exclude_plasmid,
        })
        return res["main"]

    def _run_compare_stage(
        state: PipelineState,
        stage_key: str,
        raw_db_path: str,
        policy: str,
        params: dict,
        out_fasta_name: str,
    ) -> dict:
        cfg = state["config"]
        run_dir = Path(state["run_dir"])
        use_fallback = (not has_real_blast) and bool(state.get("allow_demo_fallback")) and (engine_runner is default_engine_runner)

        if use_fallback:
            comp_res = _demo_python_compare({
                "input": state["current_fasta"],
                "db_raw_source": raw_db_path,
                "name": out_fasta_name,
                "policy": policy,
                "identity": float(params["identity"]),
                "coverage": float(params["coverage"]),
                "min_length": int(params["min_length"]),
                "evalue": float(params["evalue"]),
                "exclude_plasmid": bool(params.get("exclude_plasmid", False)),
                "export_csv": bool(cfg.get("export_evidence", True)),
            }, run_dir)
            backend = "python_demo_fallback_no_blastn"
        else:
            db_prefix = _prepare_blast_db(
                raw_db_path, f"{stage_key}_auto_db", bool(params.get("exclude_plasmid", False)), run_dir
            )
            comp_res = engine_runner("compare", {
                "input": state["current_fasta"],
                "db": db_prefix,
                "output": str(run_dir),
                "name": out_fasta_name,
                "policy": policy,
                "identity": float(params["identity"]),
                "coverage": float(params["coverage"]),
                "min_length": int(params["min_length"]),
                "evalue": float(params["evalue"]),
                "threads": int(cfg.get("threads", 4)),
                "export_csv": bool(cfg.get("export_evidence", True)),
                "export_raw": False,
                "export_rejected": False,
            })
            backend = state.get("blast_backend", "blast+")
        return comp_res, backend

    # ---- Node 1: 序列滑窗切割 ----
    def split_node(state: PipelineState) -> dict:
        cfg = state["config"]
        run_dir = Path(state["run_dir"])
        stages = dict(state.get("stages", {}))
        _persist_progress(state, "split")
        t0 = time.monotonic()

        if cfg.get("resume_from_stage") in {"db2", "db3", "primer"}:
            resume_fa = cfg["resume_input_fasta"]
            cnt = _count_fasta_records(resume_fa)
            stages["split"] = {
                "status": "reused",
                "elapsed_sec": 0.0,
                "input_count": cnt,
                "output_count": cnt,
                "note": f"断点续跑：直接载入 {Path(resume_fa).name}",
            }
            return {"stages": stages, "current_fasta": resume_fa, "current_count": cnt}

        res = engine_runner("split", {
            "input": cfg["reference_fasta"],
            "output": str(run_dir),
            "name": "chunks.fasta",
            "window": int(cfg["window"]),
            "step": int(cfg["step"]),
        })
        elapsed = round(time.monotonic() - t0, 2)
        stages["split"] = {
            "status": "done",
            "elapsed_sec": elapsed,
            "input_count": res["input_records"],
            "output_count": res["output_count"],
            "files": res.get("files", [res["main"]]),
            "note": f"{cfg['window']} / {cfg['step']} bp",
        }
        deliverables = list(state.get("deliverables", [])) + [res["main"]]
        if trace_logger:
            trace_logger.log("node_split_done", {"output_count": res["output_count"], "elapsed_sec": elapsed})
        return {
            "stages": stages,
            "current_fasta": res["main"],
            "current_count": res["output_count"],
            "deliverables": deliverables,
        }

    # ---- Node 2: DB1 种内保守筛选 ----
    def db1_node(state: PipelineState) -> dict:
        cfg = state["config"]
        stages = dict(state.get("stages", {}))
        _persist_progress(state, "db1")

        if cfg.get("resume_from_stage") in {"db2", "db3", "primer"}:
            stages["db1"] = {"status": "reused", "elapsed_sec": 0.0, "output_count": state["current_count"], "note": "已复用前序断点"}
            return {"stages": stages}

        if not str(cfg.get("db1_path", "")).strip():
            stages["db1"] = {"status": "skipped", "elapsed_sec": 0.0, "output_count": state["current_count"], "note": "未配置，已跳过"}
            return {"stages": stages}

        t0 = time.monotonic()
        res, backend = _run_compare_stage(state, "db1", cfg["db1_path"], "common", cfg["db1_params"], "db1_common.fasta")
        elapsed = round(time.monotonic() - t0, 2)
        kept = res["output_count"]
        inp = res["input_count"]
        pct = f"保留率 {round(100 * kept / inp, 1)}%" if inp else "输入 0 条"

        stages["db1"] = {
            "status": "zero" if kept == 0 else "done",
            "elapsed_sec": elapsed,
            "input_count": inp,
            "output_count": kept,
            "files": res.get("files", [res["main"]]),
            "note": pct,
            "diagnostics": res.get("diagnostics", {}),
        }
        deliverables = list(state.get("deliverables", [])) + res.get("files", [res["main"]])
        update = {
            "stages": stages,
            "blast_backend": backend,
            "current_fasta": res["main"],
            "current_count": kept,
            "deliverables": deliverables,
        }
        if kept == 0:
            update["halt_reason"] = "zero_candidates"
            update["bottleneck_stage"] = "db1"
        return update

    def route_after_db1(state: PipelineState) -> Literal["db2", "report"]:
        if state.get("halt_reason"):
            return "report"
        return "db2"

    # ---- Node 3: DB2 近缘排他筛选 ----
    def db2_node(state: PipelineState) -> dict:
        cfg = state["config"]
        stages = dict(state.get("stages", {}))
        _persist_progress(state, "db2")

        if cfg.get("resume_from_stage") in {"db3", "primer"}:
            stages["db2"] = {"status": "reused", "elapsed_sec": 0.0, "output_count": state["current_count"], "note": "已复用前序断点"}
            return {"stages": stages}

        upstream_fasta = state["current_fasta"]
        if not str(cfg.get("db2_path", "")).strip():
            stages["db2"] = {"status": "skipped", "elapsed_sec": 0.0, "output_count": state["current_count"], "note": "未配置，已跳过"}
            return {"stages": stages}

        t0 = time.monotonic()
        res, backend = _run_compare_stage(state, "db2", cfg["db2_path"], "absent", cfg["db2_params"], "db2_filtered.fasta")
        elapsed = round(time.monotonic() - t0, 2)
        kept = res["output_count"]
        rej = res["rejected_count"]

        stages["db2"] = {
            "status": "zero" if kept == 0 else "done",
            "elapsed_sec": elapsed,
            "input_count": res["input_count"],
            "output_count": kept,
            "files": res.get("files", [res["main"]]),
            "note": f"剔除近缘命中 {rej} 条",
            "diagnostics": res.get("diagnostics", {}),
        }
        deliverables = list(state.get("deliverables", [])) + res.get("files", [res["main"]])
        update = {
            "stages": stages,
            "blast_backend": backend,
            "current_fasta": res["main"],
            "current_count": kept,
            "deliverables": deliverables,
        }
        if kept == 0:
            update["halt_reason"] = "zero_candidates"
            update["bottleneck_stage"] = "db2"
            update["checkpoint_stage"] = "db2"
            update["checkpoint_fasta"] = upstream_fasta
            return update

        # 检查进入 DB3 前的大数量算力保护闸门
        guard = int(cfg.get("db3_max_input_guard", 3000))
        if (str(cfg.get("db3_path", "")).strip()
                and guard > 0
                and kept > guard
                and not bool(cfg.get("confirm_large_db3", False))):
            update["halt_reason"] = "paused_db3_gate"
            update["checkpoint_stage"] = "db3"
            update["checkpoint_fasta"] = res["main"]
        return update

    def route_after_db2(state: PipelineState) -> Literal["db3", "report"]:
        if state.get("halt_reason"):
            return "report"
        return "db3"

    # ---- Node 4: DB3 背景严筛 ----
    def db3_node(state: PipelineState) -> dict:
        cfg = state["config"]
        stages = dict(state.get("stages", {}))
        _persist_progress(state, "db3")

        if cfg.get("resume_from_stage") == "primer":
            stages["db3"] = {"status": "reused", "elapsed_sec": 0.0, "output_count": state["current_count"], "note": "已复用前序断点"}
            return {"stages": stages}

        # 若跳过了 DB2，也在进入 DB3 前检查算力闸门
        guard = int(cfg.get("db3_max_input_guard", 3000))
        if (str(cfg.get("db3_path", "")).strip()
                and guard > 0
                and state["current_count"] > guard
                and not bool(cfg.get("confirm_large_db3", False))):
            stages["db3"] = {
                "status": "paused",
                "elapsed_sec": 0.0,
                "input_count": state["current_count"],
                "output_count": state["current_count"],
                "note": f"超出保护阈值（{guard} 条），暂停等待人工确认",
            }
            return {
                "stages": stages,
                "halt_reason": "paused_db3_gate",
                "checkpoint_stage": "db3",
                "checkpoint_fasta": state["current_fasta"],
            }

        upstream_fasta = state["current_fasta"]
        if not str(cfg.get("db3_path", "")).strip():
            stages["db3"] = {"status": "skipped", "elapsed_sec": 0.0, "output_count": state["current_count"], "note": "未配置，已跳过"}
            return {"stages": stages}

        t0 = time.monotonic()
        res, backend = _run_compare_stage(state, "db3", cfg["db3_path"], "absent", cfg["db3_params"], "db3_specific.fasta")
        elapsed = round(time.monotonic() - t0, 2)
        kept = res["output_count"]
        rej = res["rejected_count"]
        fast_note = "（已启用快速排他 max_target_seqs=5）" if res.get("fast_exclusion") else ""

        stages["db3"] = {
            "status": "zero" if kept == 0 else "done",
            "elapsed_sec": elapsed,
            "input_count": res["input_count"],
            "output_count": kept,
            "files": res.get("files", [res["main"]]),
            "note": f"剔除背景命中 {rej} 条{fast_note}",
            "diagnostics": res.get("diagnostics", {}),
        }
        deliverables = list(state.get("deliverables", [])) + res.get("files", [res["main"]])
        update = {
            "stages": stages,
            "blast_backend": backend,
            "current_fasta": res["main"],
            "current_count": kept,
            "deliverables": deliverables,
        }
        if kept == 0:
            update["halt_reason"] = "zero_candidates"
            update["bottleneck_stage"] = "db3"
            update["checkpoint_stage"] = "db3"
            update["checkpoint_fasta"] = upstream_fasta
        return update

    def route_after_db3(state: PipelineState) -> Literal["primer", "report"]:
        if state.get("halt_reason"):
            return "report"
        return "primer"

    # ---- Node 5: 候选区域合并与可选 Primer3 引物探针设计 ----
    def primer_node(state: PipelineState) -> dict:
        cfg = state["config"]
        run_dir = Path(state["run_dir"])
        stages = dict(state.get("stages", {}))
        _persist_progress(state, "primer")
        t0 = time.monotonic()

        if not bool(cfg.get("run_primer_design", True)):
            res = engine_runner("merge", {
                "input": state["current_fasta"],
                "output": str(run_dir),
                "name": "candidates.fasta",
                "merge_overlaps": bool(cfg.get("merge_overlaps", True)),
                "export_csv": True,
            })
            elapsed = round(time.monotonic() - t0, 2)
            stages["primer"] = {
                "status": "done",
                "elapsed_sec": elapsed,
                "input_count": res["input_count"],
                "region_count": res["region_count"],
                "output_count": res["region_count"],
                "files": res.get("files", [res["main"]]),
                "note": f"仅合并为 {res['region_count']} 个区域（引物设计已关闭）",
            }
            deliverables = list(state.get("deliverables", [])) + res.get("files", [res["main"]])
            return {
                "stages": stages,
                "region_preview": res.get("preview", []),
                "deliverables": deliverables,
            }

        res = engine_runner("primer", {
            "input": state["current_fasta"],
            "output": str(run_dir),
            "name": "primers.csv",
            "merge_overlaps": bool(cfg.get("merge_overlaps", True)),
            "pick_probe": bool(cfg.get("pick_probe", True)),
            "export_merged": True,
            "max_targets": int(cfg.get("max_primer_targets", 50)),
            "product_min": int(cfg["product_min"]),
            "product_max": int(cfg["product_max"]),
            "primer_min_size": int(cfg["primer_min_size"]),
            "primer_max_size": int(cfg["primer_max_size"]),
            "tm_min": float(cfg["tm_min"]),
            "tm_max": float(cfg["tm_max"]),
            "gc_min": float(cfg["gc_min"]),
            "gc_max": float(cfg["gc_max"]),
            "probe_tm_min": float(cfg["probe_tm_min"]),
            "probe_tm_max": float(cfg["probe_tm_max"]),
            "num_return": int(cfg["num_return"]),
        })
        elapsed = round(time.monotonic() - t0, 2)

        # 同时生成标准命名的 candidates.fasta 便于研究者和论文脚本统一归档
        files = list(res.get("files", [res["main"]]))
        merged_src = res.get("merged_fasta")
        cand_alias = run_dir / "candidates.fasta"
        if merged_src and Path(merged_src).is_file() and not cand_alias.exists():
            shutil.copyfile(merged_src, cand_alias)
            files.append(str(cand_alias))

        note = f"合并 {res['region_count']} 个靶标，成功设计 {res['output_count']} 组引物"
        if res.get("skipped_overflow_regions", 0) > 0:
            note += f"（已优选 Top {res['evaluated_regions']} 靶标）"

        stages["primer"] = {
            "status": "zero" if res["output_count"] == 0 else "done",
            "elapsed_sec": elapsed,
            "input_count": res["input_count"],
            "region_count": res["region_count"],
            "evaluated_regions": res.get("evaluated_regions", res["region_count"]),
            "skipped_overflow_regions": res.get("skipped_overflow_regions", 0),
            "success_regions": res["success_regions"],
            "output_count": res["output_count"],
            "files": files,
            "note": note,
        }
        deliverables = list(state.get("deliverables", [])) + files
        update = {
            "stages": stages,
            "primer_preview": res.get("preview", []),
            "deliverables": deliverables,
        }
        if res["output_count"] == 0:
            update["bottleneck_stage"] = "primer"
            update["checkpoint_stage"] = "primer"
            update["checkpoint_fasta"] = state["current_fasta"]
        return update

    # ---- Node 6: 出口 ReportAgent（防幻觉客观报告生成） ----
    def report_node(state: PipelineState) -> dict:
        cfg = state["config"]
        run_dir = Path(state["run_dir"])
        stages = dict(state.get("stages", {}))
        _persist_progress(state, "report")
        t0 = time.monotonic()

        # 补齐因短路而未运行的下游节点状态为 skipped
        for k in ("db1", "db2", "db3", "primer"):
            if k not in stages:
                stages[k] = {"status": "skipped", "elapsed_sec": 0.0, "output_count": 0, "note": "前序短路，已自动跳过"}

        summary = {
            "run_name": cfg["run_name"],
            "species_name": cfg.get("species_name", ""),
            "run_dir": str(run_dir),
            "blast_backend": state.get("blast_backend", "blast+" if has_real_blast else "no_blast_executed"),
            "halt_reason": state.get("halt_reason", ""),
            "bottleneck_stage": state.get("bottleneck_stage", ""),
            "checkpoint_stage": state.get("checkpoint_stage", ""),
            "checkpoint_fasta": state.get("checkpoint_fasta", ""),
            "current_count": state.get("current_count", 0),
            "parameters": {
                k: cfg[k] for k in (
                    "window", "step", "db1_params", "db2_params", "db3_params", "threads",
                    "db3_max_input_guard", "merge_overlaps", "run_primer_design", "pick_probe",
                    "max_primer_targets", "product_min", "product_max", "primer_min_size",
                    "primer_max_size", "tm_min", "tm_max", "gc_min", "gc_max",
                    "probe_tm_min", "probe_tm_max", "num_return", "resume_from_stage",
                ) if k in cfg
            },
            "stages": stages,
            "top_primers": state.get("primer_preview", [])[:15],
            "top_regions": state.get("region_preview", [])[:15],
            "deliverables": [],
        }

        sanitized_payload = _build_sanitized_llm_summary(summary)
        report_md = ""
        report_mode = "deterministic_template"

        model = chat_model
        if model is None and is_llm_configured(env_root):
            try:
                model = make_chat_model(env_root, temperature=0.1)
            except Exception:
                model = None

        if model is not None:
            try:
                user_msg = "请基于以下本地生信流水线脱敏统计摘要 JSON 生成中文客观评估报告：\n" + json.dumps(
                    sanitized_payload, ensure_ascii=False, indent=2
                )
                if trace_logger:
                    trace_logger.log("report_llm_input", {"sanitized_summary": sanitized_payload})
                resp = model.invoke([
                    {"role": "system", "content": REPORT_SYSTEM_PROMPT},
                    {"role": "user", "content": user_msg},
                ])
                content = getattr(resp, "content", "")
                if isinstance(content, str) and content.strip():
                    report_md = content.strip()
                    report_mode = "llm_grounded"
            except Exception as exc:
                if trace_logger:
                    trace_logger.log("report_llm_fallback", {"error_type": type(exc).__name__})

        if not report_md:
            report_md = build_deterministic_report(summary)

        elapsed = round(time.monotonic() - t0, 2)
        stages["report"] = {
            "status": "done",
            "elapsed_sec": elapsed,
            "note": "LLM 客观解读" if report_mode == "llm_grounded" else "确定性模板报告",
            "mode": report_mode,
        }
        summary["stages"] = stages

        summary_path = run_dir / "summary.json"
        report_path = run_dir / "report.md"
        report_path.write_text(report_md + "\n", encoding="utf-8")

        deliverables = []
        seen = set()
        for f in list(state.get("deliverables", [])) + [str(summary_path), str(report_path)]:
            if f not in seen:
                seen.add(f)
                deliverables.append(f)
        summary["deliverables"] = deliverables
        summary_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

        final_status = "paused" if state.get("halt_reason") == "paused_db3_gate" else "done"
        _write_status(run_dir, {
            "status": final_status,
            "active_node": "finished",
            "updated_at": time.time(),
            "run_dir": str(run_dir),
            "blast_backend": summary["blast_backend"],
            "current_count": summary["current_count"],
            "halt_reason": summary["halt_reason"],
            "bottleneck_stage": summary["bottleneck_stage"],
            "checkpoint_stage": summary["checkpoint_stage"],
            "checkpoint_fasta": summary["checkpoint_fasta"],
            "stages": stages,
            "summary_path": str(summary_path),
            "report_path": str(report_path),
        })
        if trace_logger:
            trace_logger.log("report_done", {"mode": report_mode, "final_status": final_status})
        return {
            "stages": stages,
            "summary": summary,
            "report_markdown": report_md,
            "deliverables": deliverables,
        }

    graph = (
        StateGraph(PipelineState)
        .add_node("split", split_node)
        .add_node("db1", db1_node)
        .add_node("db2", db2_node)
        .add_node("db3", db3_node)
        .add_node("primer", primer_node)
        .add_node("report", report_node)
        .add_edge(START, "split")
        .add_edge("split", "db1")
        .add_conditional_edges("db1", route_after_db1, ["db2", "report"])
        .add_conditional_edges("db2", route_after_db2, ["db3", "report"])
        .add_conditional_edges("db3", route_after_db3, ["primer", "report"])
        .add_edge("primer", "report")
        .add_edge("report", END)
        .compile()
    )
    return graph


def execute_pipeline(
    cfg: PipelineConfig,
    allow_demo_fallback: bool = False,
    engine_runner: Callable[[str, dict], dict] = default_engine_runner,
    chat_model=None,
    env_root: Path = ROOT,
) -> dict:
    """同步执行一次完整（或断点恢复）的 LangGraph 多智能体流水线，并持久化全部中间状态与产物。"""
    cfg = normalize_config_paths(cfg, base_dir=env_root)
    run_dir = Path(cfg.output_dir) / cfg.run_name.strip()
    run_dir.mkdir(parents=True, exist_ok=True)
    trace = TraceLogger(run_dir / ".agent_meta" / "agent_trace.jsonl", env_root=env_root)
    trace.log("pipeline_start", {"run_name": cfg.run_name, "resume_from": cfg.resume_from_stage})

    _write_status(run_dir, {
        "status": "running",
        "active_node": "starting",
        "updated_at": time.time(),
        "run_dir": str(run_dir),
        "stages": {},
    })
    try:
        graph = build_pipeline_graph(
            engine_runner=engine_runner,
            chat_model=chat_model,
            env_root=env_root,
            trace_logger=trace,
        )
        final_state = graph.invoke({
            "config": cfg.model_dump(),
            "run_dir": str(run_dir),
            "allow_demo_fallback": allow_demo_fallback,
            "stages": {},
            "deliverables": [],
        })
        trace.log("pipeline_finish", {"halt_reason": final_state.get("halt_reason", "")})
        return final_state
    except Exception as exc:
        trace.log("pipeline_error", {"error_type": type(exc).__name__, "message": str(exc)[:600]})
        _write_status(run_dir, {
            "status": "failed",
            "active_node": "error",
            "updated_at": time.time(),
            "run_dir": str(run_dir),
            "error_message": str(exc),
        })
        raise


def submit_agent_job(cfg: PipelineConfig, allow_demo_fallback: bool = False, env_root: Path = ROOT) -> Path:
    """将核对无误的 PipelineConfig 写入任务目录并在独立后台进程启动 agent_worker.py。"""
    cfg = normalize_config_paths(cfg, base_dir=env_root)
    run_dir = Path(cfg.output_dir) / cfg.run_name.strip()
    meta_dir = run_dir / ".agent_meta"
    meta_dir.mkdir(parents=True, exist_ok=True)
    job_file = meta_dir / "job_request.json"
    job_file.write_text(
        json.dumps({"config": cfg.model_dump(), "allow_demo_fallback": allow_demo_fallback}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    _write_status(run_dir, {
        "status": "waiting",
        "active_node": "queued",
        "updated_at": time.time(),
        "run_dir": str(run_dir),
        "stages": {},
    })
    return run_dir


def launch_agent_worker(run_dir: Path):
    """独立后台进程启动 LangGraph 工作流（关闭网页或断开 SSH 后继续运行）。"""
    job_file = Path(run_dir) / ".agent_meta" / "job_request.json"
    return subprocess.Popen(
        [sys.executable, str(ROOT / "agent_worker.py"), str(job_file)],
        stdin=subprocess.DEVNULL,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        start_new_session=True,
    )


def list_recent_agent_runs(output_dir: str, limit: int = 20) -> list[dict]:
    """扫描输出目录下的历史与正在运行的多智能体任务（用于关闭浏览器后随时接回查看）。"""
    if not output_dir or not str(output_dir).strip():
        return []
    root = Path(output_dir).expanduser()
    if not root.is_dir():
        return []
    runs = []
    for child in root.iterdir():
        if not child.is_dir() or child.name.startswith("."):
            continue
        st_file = child / ".agent_meta" / "status.json"
        if st_file.is_file():
            try:
                data = json.loads(st_file.read_text(encoding="utf-8"))
                data["run_name"] = child.name
                runs.append(data)
            except Exception:
                continue
    runs.sort(key=lambda x: x.get("updated_at", 0), reverse=True)
    return runs[:limit]
