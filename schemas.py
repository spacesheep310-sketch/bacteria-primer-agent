"""多智能体流水线的 Pydantic 参数模型、标准默认值与前置确定性校验。"""
import math
import re
import shutil
from pathlib import Path
from typing import Optional

from pydantic import BaseModel, Field

import engine

SAFE_NAME_RE = re.compile(r"^[A-Za-z0-9_-]{1,64}$")


class BlastStageParams(BaseModel):
    """单层 BLAST 筛选阈值。"""
    identity: float = Field(description="最低序列一致性百分比 (0-100)")
    coverage: float = Field(description="最低单次查询覆盖率百分比 (0-100)")
    min_length: int = Field(description="最小比对长度 (bp, >=1)")
    evalue: float = Field(description="最高 E-value (>0，例如 1e-5 或 1e-200)")
    exclude_plasmid: bool = Field(default=False, description="仅当输入为 FASTA 自动建库时生效：是否排除标题含 plasmid 的记录")


def default_db1_params() -> BlastStageParams:
    return BlastStageParams(identity=99.0, coverage=99.0, min_length=100, evalue=1e-200, exclude_plasmid=False)


def default_db2_params() -> BlastStageParams:
    return BlastStageParams(identity=80.0, coverage=0.0, min_length=100, evalue=1e-5, exclude_plasmid=False)


def default_db3_params() -> BlastStageParams:
    return BlastStageParams(identity=0.0, coverage=0.0, min_length=1, evalue=1e-5, exclude_plasmid=False)


class PipelineConfig(BaseModel):
    """Tab 1 多智能体一键分析完整配置（由 ParserAgent 提取或人工核对微调）。"""
    run_name: str = Field(default="agent_run_01", description="本次任务子目录名称（仅限英文字母、数字、下划线、短横线）")
    species_name: str = Field(default="", description="目标物种或实验说明（可选，仅用于报告展示）")
    reference_fasta: str = Field(default="", description="参考基因组 FASTA 文件路径")
    output_dir: str = Field(default="", description="结果输出根目录路径（任务文件将保存在 output_dir/run_name/ 下）")

    window: int = Field(default=500, description="参考序列滑窗切割长度 (bp)")
    step: int = Field(default=100, description="参考序列滑窗步长 (bp)")

    db1_path: str = Field(default="", description="DB1 种内数据库路径（已有 BLAST 库前缀，或含基因组 FASTA 的目录/文件；留空则跳过）")
    db1_params: BlastStageParams = Field(default_factory=default_db1_params)

    db2_path: str = Field(default="", description="DB2 近缘排他库路径（已有 BLAST 库前缀，或 FASTA 目录/文件；留空则跳过）")
    db2_params: BlastStageParams = Field(default_factory=default_db2_params)

    db3_path: str = Field(default="", description="DB3 背景排他库路径（已有 BLAST 库前缀，或 FASTA 目录/文件；留空则跳过）")
    db3_params: BlastStageParams = Field(default_factory=default_db3_params)

    threads: int = Field(default=4, description="BLASTn 并行线程数")
    export_evidence: bool = Field(default=True, description="是否同步导出每层筛选明细 CSV")

    db3_max_input_guard: int = Field(
        default=3000,
        description="进入 DB3 前的片段数量保护阈值（>0 时若待比对片段超出该数且未确认放行，则自动暂停保存断点）",
    )
    confirm_large_db3: bool = Field(default=False, description="是否确认放行大数量片段继续运行 DB3")

    merge_overlaps: bool = Field(default=True, description="是否按参考坐标合并相邻或重叠的滑窗片段")
    run_primer_design: bool = Field(default=True, description="是否调用 Primer3 设计引物（关闭时仅输出合并后的候选靶标区域）")
    pick_probe: bool = Field(default=True, description="是否同时设计 TaqMan 内探针（关闭则为常规 SYBR 引物）")
    max_primer_targets: int = Field(
        default=50,
        description="送入 Primer3 的最大优选候选区域数（0 表示不限制；全量合并区域始终完整保存在 candidates.fasta）",
    )

    product_min: int = Field(default=80, description="最小扩增产物长度 (bp)")
    product_max: int = Field(default=200, description="最大扩增产物长度 (bp)")
    primer_min_size: int = Field(default=18, description="最短引物长度 (bp)")
    primer_max_size: int = Field(default=25, description="最长引物长度 (bp)")
    tm_min: float = Field(default=58.0, description="引物最低退火温度 Tm (℃)")
    tm_max: float = Field(default=62.0, description="引物最高退火温度 Tm (℃)")
    gc_min: float = Field(default=40.0, description="引物最低 GC 含量 (%)")
    gc_max: float = Field(default=60.0, description="引物最高 GC 含量 (%)")
    probe_tm_min: float = Field(default=66.0, description="TaqMan 探针最低 Tm (℃)")
    probe_tm_max: float = Field(default=72.0, description="TaqMan 探针最高 Tm (℃)")
    num_return: int = Field(default=3, description="每个候选靶标返回的引物组数 (1-20)")

    resume_from_stage: str = Field(default="", description="断点续跑起始阶段：空字符串、db2、db3 或 primer")
    resume_input_fasta: str = Field(default="", description="断点续跑直接复用的中间 FASTA 绝对路径")


class LLMExtractedPatch(BaseModel):
    """供 LLM 结构化提取的可选增量字段（未在用户自然语言中提及的字段保持 None，绝不覆盖已有默认值）。"""
    run_name: Optional[str] = Field(default=None, description="任务名称（英文/数字/下划线，仅在用户提及时填写）")
    species_name: Optional[str] = Field(default=None, description="用户提及的目标菌种名称")
    reference_fasta: Optional[str] = Field(default=None, description="用户明确给出的参考基因组文件路径")
    output_dir: Optional[str] = Field(default=None, description="用户明确给出的输出目录路径")

    window: Optional[int] = Field(default=None, description="滑窗长度 bp")
    step: Optional[int] = Field(default=None, description="滑窗步长 bp")

    db1_path: Optional[str] = Field(default=None, description="DB1 种内保守库或种内基因组目录路径；若用户明确要求跳过 DB1 则填 SKIP")
    db1_identity: Optional[float] = None
    db1_coverage: Optional[float] = None
    db1_min_length: Optional[int] = None
    db1_evalue: Optional[float] = None
    db1_exclude_plasmid: Optional[bool] = None

    db2_path: Optional[str] = Field(default=None, description="DB2 近缘排他库或目录路径；若用户明确要求不做近缘排他则填 SKIP")
    db2_identity: Optional[float] = None
    db2_coverage: Optional[float] = None
    db2_min_length: Optional[int] = None
    db2_evalue: Optional[float] = None

    db3_path: Optional[str] = Field(default=None, description="DB3 背景排他库或文件/目录路径；若用户明确要求不做背景排他则填 SKIP")
    db3_identity: Optional[float] = None
    db3_coverage: Optional[float] = None
    db3_min_length: Optional[int] = None
    db3_evalue: Optional[float] = None

    threads: Optional[int] = None
    export_evidence: Optional[bool] = None
    db3_max_input_guard: Optional[int] = None

    merge_overlaps: Optional[bool] = None
    run_primer_design: Optional[bool] = Field(default=None, description="用户若说不设计引物/只找靶点则为 False，要求设计引物则为 True")
    pick_probe: Optional[bool] = Field(default=None, description="要求设计 TaqMan 探针为 True，仅常规/SYBR 引物不要探针为 False")
    max_primer_targets: Optional[int] = None

    product_min: Optional[int] = None
    product_max: Optional[int] = None
    primer_min_size: Optional[int] = None
    primer_max_size: Optional[int] = None
    tm_min: Optional[float] = None
    tm_max: Optional[float] = None
    gc_min: Optional[float] = None
    gc_max: Optional[float] = None
    probe_tm_min: Optional[float] = None
    probe_tm_max: Optional[float] = None
    num_return: Optional[int] = None


def resolve_local_path(raw: str, base_dir: Path = engine.ROOT) -> str:
    """将相对路径（如 ./demo/reference.fasta）统一解析为本地绝对路径字符串；空字符串原样返回。"""
    text = str(raw or "").strip()
    if not text:
        return ""
    p = Path(text).expanduser()
    if not p.is_absolute():
        p = (base_dir / p).resolve()
    else:
        p = p.resolve()
    return str(p)


def normalize_config_paths(cfg: PipelineConfig, base_dir: Path = engine.ROOT) -> PipelineConfig:
    data = cfg.model_dump()
    for key in ("reference_fasta", "output_dir", "db1_path", "db2_path", "db3_path", "resume_input_fasta"):
        if data.get(key):
            data[key] = resolve_local_path(data[key], base_dir=base_dir)
    return PipelineConfig(**data)


def _validate_db_source(label: str, path_str: str) -> list[str]:
    errors = []
    if not path_str.strip():
        return errors
    p = Path(path_str).expanduser()
    if any(c.isspace() for c in str(p)):
        errors.append(f"{label} 路径不能包含空格（BLAST+ 限制）：{path_str}")
        return errors
    if engine.has_blast_db_files(p):
        return errors
    if p.is_file():
        if p.suffix.lower() not in engine.FASTA_EXT:
            errors.append(f"{label} 文件后缀须为 .fasta / .fna / .fa，或填写已建好的 BLAST 库前缀：{path_str}")
        return errors
    if p.is_dir():
        has_fa = any(
            f.is_file() and f.suffix.lower() in engine.FASTA_EXT and ".targetworkbench" not in f.parts
            for f in p.rglob("*")
        )
        if not has_fa:
            errors.append(f"{label} 目录中未找到任何 FASTA (.fasta/.fna/.fa) 文件：{path_str}")
        return errors
    errors.append(f"{label} 路径不存在（既不是已有 BLAST 库前缀，也不是已存在的 FASTA 文件或目录）：{path_str}")
    return errors


def _validate_blast_params(label: str, params: BlastStageParams) -> list[str]:
    errs = []
    if not (0.0 <= params.identity <= 100.0):
        errs.append(f"{label} 最低一致性须在 0–100% 之间")
    if not (0.0 <= params.coverage <= 100.0):
        errs.append(f"{label} 最低覆盖率须在 0–100% 之间")
    if params.min_length < 1:
        errs.append(f"{label} 最小比对长度须 ≥ 1 bp")
    if not math.isfinite(params.evalue) or params.evalue <= 0:
        errs.append(f"{label} E-value 须为大于 0 的数字")
    return errs


def validate_pipeline_config(
    cfg: PipelineConfig,
    check_blast_tools: bool = True,
    allow_existing_paused_dir: bool = False,
) -> list[str]:
    """执行严格确定性前置校验，返回人类可读的中文问题列表；空列表代表可安全启动。"""
    errors: list[str] = []

    if not SAFE_NAME_RE.fullmatch(cfg.run_name.strip()):
        errors.append("任务名称 run_name 须为 1–64 位英文字母、数字、下划线或短横线（例如 demo_agent_run）")

    # 输出目录检查
    if not cfg.output_dir.strip():
        errors.append("缺少输出目录 output_dir")
    else:
        out_root = Path(cfg.output_dir).expanduser()
        if not out_root.is_dir():
            errors.append(f"输出目录不存在，请先创建或填写真实目录：{cfg.output_dir}")
        elif any(c.isspace() for c in str(out_root)):
            errors.append(f"输出目录路径请勿包含空格（避免 BLAST+ 建库/比对异常）：{cfg.output_dir}")
        else:
            run_dir = out_root / cfg.run_name.strip()
            if run_dir.exists() and not allow_existing_paused_dir:
                errors.append(f"任务输出子目录已存在（防止覆盖旧结果，请更换 run_name）：{run_dir}")

    # 输入序列检查（支持从中间断点续跑或从头切窗）
    if cfg.resume_from_stage:
        if cfg.resume_from_stage not in {"db2", "db3", "primer"}:
            errors.append(f"不支持的断点续跑阶段：{cfg.resume_from_stage}")
        res_fa = Path(cfg.resume_input_fasta).expanduser() if cfg.resume_input_fasta.strip() else None
        if not res_fa or not res_fa.is_file():
            errors.append(f"断点续跑所需的中间 FASTA 文件不存在：{cfg.resume_input_fasta}")
    else:
        if not cfg.reference_fasta.strip():
            errors.append("缺少参考基因组路径 reference_fasta")
        else:
            ref_p = Path(cfg.reference_fasta).expanduser()
            if not ref_p.is_file():
                errors.append(f"参考基因组文件不存在：{cfg.reference_fasta}")

    if cfg.window < 1 or cfg.step < 1:
        errors.append("切割长度 window 和步长 step 须为正整数")
    elif cfg.step > cfg.window:
        errors.append(f"步长 step ({cfg.step} bp) 不能大于切割长度 window ({cfg.window} bp)")

    # 数据库配置检查
    has_any_db = any(p.strip() for p in (cfg.db1_path, cfg.db2_path, cfg.db3_path))
    if not has_any_db and cfg.resume_from_stage != "primer":
        errors.append("至少需要配置 DB1 / DB2 / DB3 中的一个本地数据库路径")

    if cfg.db1_path.strip() and not cfg.resume_from_stage:
        errors.extend(_validate_db_source("DB1 种内数据库", cfg.db1_path))
        errors.extend(_validate_blast_params("DB1", cfg.db1_params))
    if cfg.db2_path.strip() and cfg.resume_from_stage not in {"db3", "primer"}:
        errors.extend(_validate_db_source("DB2 近缘数据库", cfg.db2_path))
        errors.extend(_validate_blast_params("DB2", cfg.db2_params))
    if cfg.db3_path.strip() and cfg.resume_from_stage != "primer":
        errors.extend(_validate_db_source("DB3 背景数据库", cfg.db3_path))
        errors.extend(_validate_blast_params("DB3", cfg.db3_params))

    if cfg.threads < 1:
        errors.append("线程数 threads 须 ≥ 1")
    if cfg.db3_max_input_guard < 0:
        errors.append("DB3 片段保护阈值 db3_max_input_guard 不能为负数")
    if cfg.max_primer_targets < 0:
        errors.append("最大引物设计靶标数 max_primer_targets 不能为负数")

    # Primer3 参数检查
    if cfg.run_primer_design:
        if cfg.product_min < 40 or cfg.product_min > cfg.product_max:
            errors.append("产物长度范围非法（需满足 40 ≤ product_min ≤ product_max）")
        if cfg.primer_min_size < 12 or cfg.primer_min_size > cfg.primer_max_size or cfg.primer_max_size > 40:
            errors.append("引物长度范围非法（需满足 12 ≤ primer_min_size ≤ primer_max_size ≤ 40）")
        if cfg.tm_min > cfg.tm_max:
            errors.append("引物最低 Tm 不能高于最高 Tm")
        if not (0.0 <= cfg.gc_min <= cfg.gc_max <= 100.0):
            errors.append("引物 GC 含量须在 0–100% 且最小值不大于最大值")
        if cfg.pick_probe and cfg.probe_tm_min > cfg.probe_tm_max:
            errors.append("探针最低 Tm 不能高于最高 Tm")
        if not (1 <= cfg.num_return <= 20):
            errors.append("每条靶标返回引物组数须在 1–20 之间")

    # BLAST+ 可执行文件检查（仅当需要运行 BLAST 阶段时检查）
    needs_blast = has_any_db and cfg.resume_from_stage != "primer"
    if check_blast_tools and needs_blast:
        missing_tools = [t for t in ("blastn", "makeblastdb", "blastdbcmd") if shutil.which(t) is None]
        if missing_tools:
            errors.append(f"当前环境未检测到 BLAST+ 工具（缺少 {', '.join(missing_tools)}），请在激活含 blast 的 Conda 环境后运行")

    return errors
