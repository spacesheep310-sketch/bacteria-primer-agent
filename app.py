"""特异性靶标挖掘与引物设计平台：双标签页模式（Tab 1 AI 智能体一键分析 + Tab 2 分步手动分析）。"""
import csv
import html
import json
import shutil
import time
from pathlib import Path

import streamlit as st

from agent_graph import (
    launch_agent_worker,
    list_recent_agent_runs,
    load_run_status,
    parse_natural_language_request,
    submit_agent_job,
)
from engine import launch, latest_job, load_job, submit
from schemas import PipelineConfig, normalize_config_paths, validate_pipeline_config

ROOT = Path(__file__).resolve().parent
HAS_BLAST = all(shutil.which(name) is not None for name in ("makeblastdb", "blastn", "blastdbcmd"))

st.set_page_config(page_title="特异性靶标挖掘与引物设计平台", layout="wide")
st.markdown("<style>" + (ROOT / "ui.css").read_text(encoding="utf-8") + "</style>", unsafe_allow_html=True)

# 后台子进程清理与两组互不冲突的状态初始化
st.session_state["_processes"] = [p for p in st.session_state.get("_processes", []) if p.poll() is None]

# Tab 2（分步手动分析）原始状态键保持 100% 不变
for key, value in {
    "split_name": "reference_chunks.fasta",
    "split_window": 500,
    "split_step": 100,
    "build_name": "genome_db",
    "compare_name": "retained.fasta",
    "policy": "保留无合格命中的片段",
    "primer_name": "primers.csv",
}.items():
    if key not in st.session_state:
        st.session_state[key] = value

# Tab 1（AI 智能体一键分析）独立 ag_ 前缀状态键
if "ag_config" not in st.session_state:
    (ROOT / "results").mkdir(exist_ok=True)
    st.session_state["ag_config"] = PipelineConfig(
        run_name="agent_run_01",
        output_dir=str(ROOT / "results"),
    ).model_dump()
if "ag_prompt" not in st.session_state:
    st.session_state["ag_prompt"] = ""
if "ag_parse_note" not in st.session_state:
    st.session_state["ag_parse_note"] = ""
if "ag_active_run_dir" not in st.session_state:
    st.session_state["ag_active_run_dir"] = ""
if "ag_demo_fallback" not in st.session_state:
    st.session_state["ag_demo_fallback"] = not HAS_BLAST

# 顶部蓝色长方形白字主标题
st.markdown(
    '<div class="title-banner"><h1>特异性靶标挖掘与引物设计平台</h1></div>',
    unsafe_allow_html=True,
)


def heading(index: str, title: str, subtitle: str = ""):
    sub_html = f"<p>{html.escape(subtitle)}</p>" if subtitle else ""
    st.markdown(
        f'<div class="nodehead"><div class="nodeindex">{html.escape(index)}</div>'
        f"<div><h2>{html.escape(title)}</h2>{sub_html}</div></div>",
        unsafe_allow_html=True,
    )


# ==================== Tab 1 回调函数与辅助渲染 ====================

def _next_unique_run_name(out_dir: str, base_name: str) -> str:
    out_p = Path(out_dir).expanduser() if out_dir.strip() else (ROOT / "results")
    candidate = base_name
    idx = 2
    while (out_p / candidate).exists():
        candidate = f"{base_name}_{idx}"
        idx += 1
    return candidate


def _sync_widgets_from_ag_config(cfg: PipelineConfig):
    st.session_state["ag_w_run_name"] = cfg.run_name
    st.session_state["ag_w_ref"] = cfg.reference_fasta
    st.session_state["ag_w_out"] = cfg.output_dir
    st.session_state["ag_w_db1"] = cfg.db1_path
    st.session_state["ag_w_db2"] = cfg.db2_path
    st.session_state["ag_w_db3"] = cfg.db3_path
    st.session_state["ag_w_win"] = cfg.window
    st.session_state["ag_w_step"] = cfg.step
    st.session_state["ag_w_threads"] = cfg.threads
    st.session_state["ag_w_guard"] = cfg.db3_max_input_guard
    st.session_state["ag_w_max_pri"] = cfg.max_primer_targets
    st.session_state["ag_w_pmin"] = cfg.product_min
    st.session_state["ag_w_pmax"] = cfg.product_max
    st.session_state["ag_w_tmin"] = cfg.tm_min
    st.session_state["ag_w_tmax"] = cfg.tm_max
    st.session_state["ag_w_ptmin"] = cfg.probe_tm_min
    st.session_state["ag_w_ptmax"] = cfg.probe_tm_max
    st.session_state["ag_chk_primer"] = cfg.run_primer_design
    st.session_state["ag_chk_probe"] = cfg.pick_probe
    st.session_state["ag_chk_evidence"] = cfg.export_evidence


def fill_agent_demo():
    (ROOT / "results").mkdir(exist_ok=True)
    run_name = _next_unique_run_name(str(ROOT / "results"), "demo_agent_run")
    demo_cfg = PipelineConfig(
        run_name=run_name,
        species_name="Demo 教学示例",
        reference_fasta=str(ROOT / "demo" / "reference.fasta"),
        output_dir=str(ROOT / "results"),
        window=500,
        step=500,
        db1_path=str(ROOT / "demo" / "targets"),
        db2_path="",
        db3_path=str(ROOT / "demo" / "background.fasta"),
        threads=4,
        run_primer_design=True,
        pick_probe=True,
        export_evidence=True,
    )
    st.session_state["ag_prompt"] = (
        f"使用 demo 教学数据测试完整流程：对 {ROOT / 'demo/reference.fasta'} 按 500/500 bp 切割，"
        f"经 {ROOT / 'demo/targets'} 做种内保守筛选，再用 {ROOT / 'demo/background.fasta'} 做背景排他，"
        f"合并候选区域并设计 TaqMan 引物探针，输出到 {ROOT / 'results'}。"
    )
    st.session_state["ag_config"] = demo_cfg.model_dump()
    _sync_widgets_from_ag_config(demo_cfg)
    if not HAS_BLAST:
        st.session_state["ag_demo_fallback"] = True
    st.session_state["ag_parse_note"] = "已填入 Demo 教学数据路径与标准参数，可直接点击右侧「确认参数并启动分析」。"


def _queue_ag_config_sync(cfg: PipelineConfig):
    """登记待同步的表单状态，在下一次脚本顶部实例化任何控件之前安全写入 session_state。"""
    st.session_state["ag_config"] = cfg.model_dump()
    st.session_state["_ag_pending_sync"] = cfg.model_dump()


def _collect_current_ag_config() -> PipelineConfig:
    base = dict(st.session_state["ag_config"])
    if "ag_w_run_name" in st.session_state:
        base.update(
            run_name=st.session_state["ag_w_run_name"],
            reference_fasta=st.session_state["ag_w_ref"],
            output_dir=st.session_state["ag_w_out"],
            db1_path=st.session_state["ag_w_db1"],
            db2_path=st.session_state["ag_w_db2"],
            db3_path=st.session_state["ag_w_db3"],
            window=int(st.session_state["ag_w_win"]),
            step=int(st.session_state["ag_w_step"]),
            threads=int(st.session_state["ag_w_threads"]),
            db3_max_input_guard=int(st.session_state["ag_w_guard"]),
            max_primer_targets=int(st.session_state["ag_w_max_pri"]),
            product_min=int(st.session_state["ag_w_pmin"]),
            product_max=int(st.session_state["ag_w_pmax"]),
            tm_min=float(st.session_state["ag_w_tmin"]),
            tm_max=float(st.session_state["ag_w_tmax"]),
            probe_tm_min=float(st.session_state["ag_w_ptmin"]),
            probe_tm_max=float(st.session_state["ag_w_ptmax"]),
            run_primer_design=bool(st.session_state["ag_chk_primer"]),
            pick_probe=bool(st.session_state["ag_chk_probe"]),
            export_evidence=bool(st.session_state["ag_chk_evidence"]),
        )
    cfg = normalize_config_paths(PipelineConfig(**base), base_dir=ROOT)
    st.session_state["ag_config"] = cfg.model_dump()
    return cfg


def on_parse_prompt():
    cur_before = _collect_current_ag_config()
    parsed_cfg, meta = parse_natural_language_request(
        st.session_state.get("ag_prompt", ""), base_config=cur_before, env_root=ROOT
    )
    st.session_state["ag_config"] = parsed_cfg.model_dump()
    _sync_widgets_from_ag_config(parsed_cfg)
    st.session_state["ag_parse_note"] = meta["message"]


def _render_step_strip(status_data: dict):
    stages = status_data.get("stages", {})
    active = status_data.get("active_node", "")
    overall = status_data.get("status", "waiting")

    defs = [
        ("01", "Parser", "参数解析", "parser"),
        ("02", "Split", "滑窗切分", "split"),
        ("03", "DB1", "种内保守", "db1"),
        ("04", "DB2", "近缘排他", "db2"),
        ("05", "DB3", "背景严筛", "db3"),
        ("06", "Primer3", "合并与引物", "primer"),
        ("07", "Report", "客观报告", "report"),
    ]
    cards = []
    for num, name, label, key in defs:
        if key == "parser":
            cls, st_txt, tm_txt = "done", "已确认", "—"
        else:
            info = stages.get(key, {})
            raw_st = info.get("status", "")
            tm_val = info.get("elapsed_sec")
            tm_txt = f"{tm_val}s" if isinstance(tm_val, (int, float)) and raw_st in {"done", "zero"} else "—"
            if raw_st == "done":
                cls, st_txt = "done", "已完成"
            elif raw_st == "reused":
                cls, st_txt = "reused", "已复用"
            elif raw_st in {"zero", "paused"}:
                cls, st_txt = "warn", ("筛余 0" if raw_st == "zero" else "已暂停")
            elif raw_st == "skipped":
                cls, st_txt = "", "已跳过"
            elif active == key and overall in {"running", "waiting"}:
                cls, st_txt = "running", "运行中"
            elif overall == "failed" and active == key:
                cls, st_txt = "failed", "异常中止"
            else:
                cls, st_txt = "", "待执行"
        cards.append(
            f'<div class="step-card {cls}">'
            f'<div class="step-top"><span>{num}</span><span>{html.escape(tm_txt)}</span></div>'
            f'<div class="step-title">{html.escape(name)}</div>'
            f'<div class="step-sub">{html.escape(label)} · {html.escape(st_txt)}</div>'
            f"</div>"
        )
    st.markdown('<div class="step-grid">' + "".join(cards) + "</div>", unsafe_allow_html=True)


def _render_funnel_table(summary: dict):
    stages = summary.get("stages", {})
    params = summary.get("parameters", {})
    rows = []

    sp = stages.get("split", {})
    if sp:
        rows.append(("初始滑窗片段", f"{sp.get('output_count', 0)} 条", sp.get("note", "")))

    for key, title in (("db1", "DB1 种内保守"), ("db2", "DB2 近缘排他"), ("db3", "DB3 背景严筛")):
        info = stages.get(key, {})
        st_code = info.get("status", "")
        if st_code in {"done", "zero"}:
            rows.append((title, f"{info.get('output_count', 0)} 条", info.get("note", "")))
        elif st_code == "reused":
            rows.append((title, "已复用", info.get("note", "")))
        elif st_code == "paused":
            rows.append((title, "暂停待确认", info.get("note", "")))
        else:
            rows.append((title, "—", info.get("note", "未配置，已跳过")))

    pri = stages.get("primer", {})
    if pri.get("status") in {"done", "zero"}:
        rows.append(("合并候选靶标", f"{pri.get('region_count', 0)} 个", f"输入 {pri.get('input_count', 0)} 条片段"))
        if params.get("run_primer_design", True):
            rows.append(("合格引物探针组", f"{pri.get('output_count', 0)} 组", pri.get("note", "")))
        else:
            rows.append(("Primer3 引物设计", "—", "已按设置关闭"))

    tr_html = "".join(
        f"<tr><td>{html.escape(a)}</td>"
        f'<td class="num">{html.escape(b)}</td>'
        f'<td class="note">{html.escape(c)}</td></tr>'
        for a, b in [(r[0], r[1]) for r in rows]
        for c in []
    )
    tr_html = "".join(
        f"<tr><td>{html.escape(r[0])}</td>"
        f'<td class="num">{html.escape(r[1])}</td>'
        f'<td class="note">{html.escape(r[2])}</td></tr>'
        for r in rows
    )
    st.markdown(
        '<table class="funnel-table"><thead><tr>'
        "<th>处理阶段</th><th>数量统计</th><th>说明</th>"
        f"</tr></thead><tbody>{tr_html}</tbody></table>",
        unsafe_allow_html=True,
    )


def _launch_quick_resume(base_summary: dict, mode: str):
    """一键从断点续跑（如确认放行 DB3，或放宽 DB2 覆盖率/Primer3 参数后从中间文件继续）。"""
    req_file = Path(base_summary["run_dir"]) / ".agent_meta" / "job_request.json"
    if req_file.is_file():
        req_payload = json.loads(req_file.read_text(encoding="utf-8"))
        cfg_data = req_payload["config"]
        demo_fb = bool(req_payload.get("allow_demo_fallback", not HAS_BLAST))
    else:
        cfg_data = dict(st.session_state["ag_config"])
        demo_fb = bool(st.session_state.get("ag_demo_fallback", not HAS_BLAST))

    out_dir = cfg_data["output_dir"]
    cp_stage = base_summary.get("checkpoint_stage", "")
    cp_fasta = base_summary.get("checkpoint_fasta", "")

    if mode == "confirm_db3":
        cfg_data["run_name"] = _next_unique_run_name(out_dir, cfg_data["run_name"] + "_db3")
        cfg_data["resume_from_stage"] = "db3"
        cfg_data["resume_input_fasta"] = cp_fasta
        cfg_data["confirm_large_db3"] = True
    elif mode == "relax_exclusion_cov50":
        cfg_data["run_name"] = _next_unique_run_name(out_dir, cfg_data["run_name"] + "_cov50")
        cfg_data["resume_from_stage"] = cp_stage
        cfg_data["resume_input_fasta"] = cp_fasta
        p_key = f"{cp_stage}_params"
        p_dict = dict(cfg_data.get(p_key, {}))
        p_dict["coverage"] = 50.0
        p_dict["min_length"] = max(200, int(p_dict.get("min_length", 100)))
        cfg_data[p_key] = p_dict
    elif mode == "relax_primer":
        cfg_data["run_name"] = _next_unique_run_name(out_dir, cfg_data["run_name"] + "_primer_relax")
        cfg_data["resume_from_stage"] = "primer"
        cfg_data["resume_input_fasta"] = cp_fasta
        cfg_data["product_min"] = min(70, int(cfg_data.get("product_min", 80)))
        cfg_data["product_max"] = max(250, int(cfg_data.get("product_max", 200)))
        cfg_data["tm_min"] = min(56.0, float(cfg_data.get("tm_min", 58.0)))
        cfg_data["tm_max"] = max(63.0, float(cfg_data.get("tm_max", 62.0)))

    new_cfg = PipelineConfig(**cfg_data)
    _queue_ag_config_sync(new_cfg)
    run_dir = submit_agent_job(new_cfg, allow_demo_fallback=demo_fb, env_root=ROOT)
    proc = launch_agent_worker(run_dir)
    st.session_state["_processes"].append(proc)
    st.session_state["ag_active_run_dir"] = str(run_dir)


# ==================== Tab 2（分步手动分析）原始辅助函数 ====================

def fill_demo():
    try:
        (ROOT / "results").mkdir(exist_ok=True)
        (ROOT / "databases").mkdir(exist_ok=True)
        values = dict(
            split_input=str(ROOT / "demo/reference.fasta"),
            split_output=str(ROOT / "results"),
            split_name="chunks.fasta",
            split_window=500,
            split_step=500,
            build_input=str(ROOT / "demo/targets"),
            build_output=str(ROOT / "databases"),
            build_name="target_db",
            compare_input=str(ROOT / "results/chunks.fasta"),
            compare_db=str(ROOT / "databases/target_db"),
            compare_output=str(ROOT / "results"),
            compare_name="common.fasta",
            policy="保留所有基因组均命中的片段",
            primer_input=str(ROOT / "results/specific.fasta"),
            primer_output=str(ROOT / "results"),
            primer_name="primers.csv",
        )
        st.session_state.update(values)
        st.session_state.pop("demo_error", None)
    except OSError as exc:
        st.session_state["demo_error"] = str(exc)


def paste_query(path):
    st.session_state["compare_input"] = path


def paste_database(path):
    st.session_state["compare_db"] = path


def paste_primer(path):
    st.session_state["primer_input"] = path


def start(kind, config):
    try:
        state, task_id = submit(dict(config, kind=kind))
        process = launch(state, task_id)
        st.session_state["_processes"].append(process)
        st.session_state["task_" + kind] = (str(state), task_id)
        st.success("已开始，可在下面刷新查看进度。")
    except Exception as exc:
        st.error(str(exc))


def result_panel(kind, output):
    reference = st.session_state.get("task_" + kind)
    if reference is None and output.strip():
        try:
            reference = latest_job(Path(output).expanduser().resolve(), kind)
        except (OSError, ValueError):
            reference = None
    if reference is None:
        return
    st.button("刷新进度", key="refresh_" + kind)
    try:
        task = load_job(Path(reference[0]), reference[1])
    except Exception as exc:
        st.error(f"读取进度失败：{exc}")
        return
    if task["status"] in {"waiting", "running"}:
        st.info("正在后台处理，请稍后点击「刷新进度」。")
        return
    if task["status"] == "failed":
        st.error(task["message"])
        with st.expander("查看运行信息"):
            st.code(task["log"] or "请核对输入与参数。", language="text")
        return
    result = task["result"]
    st.success("处理完成")
    if kind == "split":
        a, b = st.columns(2)
        a.metric("产生的片段", result["output_count"])
        b.metric("长度不足的参考记录", result["short_records"])
    elif kind == "build":
        a, b = st.columns(2)
        a.metric("基因组文件", result["genome_files"])
        b.metric("建库序列", result["sequence_count"])
    elif kind == "primer":
        a, b, c, d = st.columns(4)
        a.metric("输入片段", result["input_count"])
        b.metric("候选区域", result["region_count"])
        c.metric("成功设计区域", result["success_regions"])
        d.metric("生成引物组数", result["output_count"])
    else:
        a, b, c = st.columns(3)
        a.metric("输入片段", result["input_count"])
        b.metric("保留片段", result["output_count"])
        c.metric("未保留片段", result["rejected_count"])

    label = {"build": "数据库前缀", "primer": "输出引物表 CSV"}.get(kind, "输出 FASTA")
    st.write(label)
    st.code(result["main"], language="text")
    if kind == "primer" and result.get("merged_fasta"):
        st.write("合并后的候选区域 FASTA")
        st.code(result["merged_fasta"], language="text")

    if kind == "build":
        st.button("将这个数据库填入节点 03", key="use_db_" + reference[1],
                  on_click=paste_database, args=(result["main"],))
    elif kind == "split":
        st.button("将这个 FASTA 填入节点 03", key="use_fasta_" + reference[1],
                  on_click=paste_query, args=(result["main"],))
    elif kind == "compare":
        b1, b2 = st.columns([1, 1])
        b1.button("将这个 FASTA 填入节点 03", key="use_fasta_" + reference[1],
                  on_click=paste_query, args=(result["main"],))
        b2.button("将这个 FASTA 填入节点 04（设计引物）", key="use_primer_" + reference[1],
                  on_click=paste_primer, args=(result["main"],))

    if kind == "primer" and result.get("preview"):
        st.caption(f"引物与探针结果预览（前 {len(result['preview'])} 行，完整结果见上方 CSV）：")
        st.dataframe(result["preview"], hide_index=True)

    with st.expander("结果预览与可选下载"):
        if kind != "primer" and result.get("preview"):
            st.caption(f"预览前 {len(result['preview'])} 条；完整明细请在运行前勾选导出 CSV。")
            st.dataframe(result["preview"], hide_index=True)
        for value in result.get("files", []):
            path = Path(value)
            st.caption(path.name)
            if path.suffix.lower() in {".fasta", ".fna", ".fa", ".csv", ".tsv"} and path.is_file():
                if path.stat().st_size <= 20_000_000:
                    st.download_button("下载 " + path.name, path.read_bytes(),
                                       file_name=path.name, key=kind + "_" + str(path))
                else:
                    st.caption("文件较大，请用 Xftp 或 VS Code 从输出目录取回。")
        st.caption("各次设置保存在输出目录的隐藏记录中。再次运行用新文件名，便于比较结果。")
        st.code(json.dumps(result.get("parameters", {}), ensure_ascii=False, indent=2), language="json")


# ==================== 双标签页主体 ====================

tab_agent, tab_manual = st.tabs(["AI 智能体一键分析", "分步手动分析"])

# -------------------- TAB 1: AI 智能体一键分析 --------------------
with tab_agent:
    pending_sync = st.session_state.pop("_ag_pending_sync", None)
    if pending_sync is not None:
        _sync_widgets_from_ag_config(PipelineConfig(**pending_sync))
    init_cfg = PipelineConfig(**st.session_state["ag_config"])
    if "ag_w_run_name" not in st.session_state:
        _sync_widgets_from_ag_config(init_cfg)

    # 后台任务恢复与进度刷新栏（支持跨天长任务关闭网页后重新接回）
    recent_runs = list_recent_agent_runs(st.session_state.get("ag_w_out", str(ROOT / "results")))
    if recent_runs:
        bar_c1, bar_c2 = st.columns([4, 1])
        status_labels = {"done": "已完成", "running": "运行中", "waiting": "排队中", "paused": "断点暂停", "failed": "执行失败"}
        options_map = {
            f"{r['run_name']}（{status_labels.get(r.get('status'), r.get('status', ''))}）": r["run_dir"]
            for r in recent_runs
        }
        cur_dir = st.session_state.get("ag_active_run_dir", "")
        labels_list = list(options_map.keys())
        default_idx = next((i for i, k in enumerate(labels_list) if options_map[k] == cur_dir), 0)
        chosen_label = bar_c1.selectbox(
            "后台任务接回（关闭网页后后台继续执行，随时可恢复查看）",
            labels_list,
            index=default_idx,
            key="ag_history_select",
        )
        if chosen_label:
            st.session_state["ag_active_run_dir"] = options_map[chosen_label]
        bar_c2.write("")
        bar_c2.button("刷新后台进度", key="ag_refresh_btn", use_container_width=True)

    # 上区：左右双栏（01 自然语言输入 ｜ JSON 参数核对与一键启动）
    col_left, col_right = st.columns([7, 5], gap="medium")

    with col_left:
        with st.container(key="ag_card_input"):
            top_h, top_demo = st.columns([3, 1])
            with top_h:
                heading("01", "自然语言任务输入")
            with top_demo:
                st.button("填入 Demo 示例", key="ag_fill_demo_btn", on_click=fill_agent_demo, use_container_width=True)

            st.text_area(
                "自然语言描述",
                key="ag_prompt",
                height=110,
                label_visibility="collapsed",
                placeholder="例如：对 /data/ref.fna 按 500/100 bp 切窗，经 /data/db1 种内保守与 /data/db2 近缘排他筛选后，合并候选区域并设计 TaqMan 引物探针，输出到 /data/results。",
            )

            ck1, ck2, ck3 = st.columns(3)
            ck1.checkbox("合并区域并设计引物（Primer3）", key="ag_chk_primer")
            ck2.checkbox("同时设计 TaqMan 探针", key="ag_chk_probe")
            ck3.checkbox("导出筛选明细 CSV", key="ag_chk_evidence")

            if not HAS_BLAST:
                st.checkbox(
                    "本机未检测到 BLAST+：对小体积 Demo 启用内置教学模拟比对（Linux 环境自动调用真实 BLAST+）",
                    key="ag_demo_fallback",
                )

            with st.expander("展开补充或微调：本地路径、算力保护与 Primer3 常用参数", expanded=False):
                r1, r2 = st.columns([1, 2])
                r1.text_input("任务子目录名 (run_name)", key="ag_w_run_name")
                r2.text_input("结果输出根目录 (output_dir)", key="ag_w_out", placeholder="/data/results")
                st.text_input("参考基因组 FASTA 路径 (reference_fasta)", key="ag_w_ref", placeholder="/data/ref.fna")
                st.text_input("DB1 种内数据库前缀或 FASTA 目录（留空跳过）", key="ag_w_db1")
                d2, d3 = st.columns(2)
                d2.text_input("DB2 近缘排他库前缀或目录（留空跳过）", key="ag_w_db2")
                d3.text_input("DB3 背景排他库前缀或目录（留空跳过）", key="ag_w_db3")

                s1, s2, s3, s4 = st.columns(4)
                s1.number_input("切割长度 (bp)", min_value=1, step=50, key="ag_w_win")
                s2.number_input("步长 (bp)", min_value=1, step=50, key="ag_w_step")
                s3.number_input("BLAST 线程数", min_value=1, step=1, key="ag_w_threads")
                s4.number_input("DB3 暂停阈值", min_value=0, step=500, key="ag_w_guard",
                                help="待进入 DB3 的片段超过该数量时自动暂停提示确认；0 表示不限制。")

                p1, p2, p3, p4 = st.columns(4)
                p1.number_input("最小产物 (bp)", min_value=40, step=10, key="ag_w_pmin")
                p2.number_input("最大产物 (bp)", min_value=50, step=10, key="ag_w_pmax")
                p3.number_input("引物最低 Tm (℃)", min_value=40.0, max_value=80.0, step=0.5, key="ag_w_tmin")
                p4.number_input("引物最高 Tm (℃)", min_value=40.0, max_value=85.0, step=0.5, key="ag_w_tmax")

                q1, q2, q3 = st.columns(3)
                q1.number_input("探针最低 Tm (℃)", min_value=45.0, max_value=85.0, step=0.5, key="ag_w_ptmin")
                q2.number_input("探针最高 Tm (℃)", min_value=45.0, max_value=90.0, step=0.5, key="ag_w_ptmax")
                q3.number_input("Primer3 优选靶标上限", min_value=0, step=10, key="ag_w_max_pri",
                                help="候选合并区域过多时仅对排序前 N 个区域设计引物，0 表示不限制。")

            st.button("解析为 JSON 参数", key="ag_parse_btn", on_click=on_parse_prompt)

            if st.session_state.get("ag_parse_note"):
                st.caption(st.session_state["ag_parse_note"])

    current_cfg = _collect_current_ag_config()
    allow_fb = (not HAS_BLAST) and bool(st.session_state.get("ag_demo_fallback", False))
    validation_errors = validate_pipeline_config(current_cfg, check_blast_tools=not allow_fb)

    with col_right:
        with st.container(key="ag_json_box"):
            badge_html = (
                '<span class="badge-ok">校验通过</span>'
                if not validation_errors
                else f'<span class="badge-err">待补全（{len(validation_errors)} 项）</span>'
            )
            st.markdown(
                f'<div class="json-header"><span>解析参数预览（JSON）</span>{badge_html}</div>',
                unsafe_allow_html=True,
            )
            if validation_errors:
                st.error("启动前需修正以下配置：\n- " + "\n- ".join(validation_errors))

            preview_dict = current_cfg.model_dump()
            if not preview_dict.get("resume_from_stage"):
                preview_dict.pop("resume_from_stage", None)
                preview_dict.pop("resume_input_fasta", None)
            st.code(json.dumps(preview_dict, ensure_ascii=False, indent=2), language="json", height=255)

            launch_clicked = st.button(
                "确认参数并启动分析",
                key="ag_launch_btn",
                type="primary",
                disabled=bool(validation_errors),
                use_container_width=True,
            )
            if launch_clicked:
                try:
                    run_dir = submit_agent_job(current_cfg, allow_demo_fallback=allow_fb, env_root=ROOT)
                    proc = launch_agent_worker(run_dir)
                    st.session_state["_processes"].append(proc)
                    st.session_state["ag_active_run_dir"] = str(run_dir)
                    # 自动递增下一次默认 run_name，避免用户连续提交撞名
                    next_cfg = current_cfg.model_copy(
                        update={
                            "run_name": _next_unique_run_name(current_cfg.output_dir, current_cfg.run_name),
                            "resume_from_stage": "",
                            "resume_input_fasta": "",
                            "confirm_large_db3": False,
                        }
                    )
                    _queue_ag_config_sync(next_cfg)
                    st.rerun()
                except Exception as exc:
                    st.error(f"启动任务失败：{exc}")

    # 中区与下区：节点状态监控、断点干预、统一字号统计表、结果与 AI 报告
    active_dir_str = st.session_state.get("ag_active_run_dir", "")
    if active_dir_str and Path(active_dir_str).is_dir():
        active_dir = Path(active_dir_str)
        status_info = load_run_status(active_dir) or {"status": "waiting", "stages": {}}
        run_status = status_info.get("status", "waiting")

        with st.container(key="ag_card_progress"):
            h_left, h_right = st.columns([3, 2])
            with h_left:
                heading("02", "流程节点与筛选统计")
            with h_right:
                st.caption(f"结果目录：`{active_dir}`")

            _render_step_strip(status_info)

            if run_status in {"waiting", "running"}:
                st.info("多智能体工作流正在后台进程运行中（即使关闭浏览器也不会中断）。点击上方「刷新后台进度」可更新最新节点状态。")
            elif run_status == "failed":
                st.error(f"任务执行异常中止：{status_info.get('error_message', '请检查输入文件与日志')}")

            summary_file = active_dir / "summary.json"
            summary_data = (
                json.loads(summary_file.read_text(encoding="utf-8"))
                if summary_file.is_file()
                else None
            )

            if summary_data:
                halt_reason = summary_data.get("halt_reason", "")
                bneck = summary_data.get("bottleneck_stage", "")
                cp_fasta = summary_data.get("checkpoint_fasta", "")

                # 断点干预操作区（算力保护暂停 或 零候选快速续跑）
                if halt_reason == "paused_db3_gate" and cp_fasta:
                    st.warning(
                        f"算力保护闸门已触发：当前待进入 DB3 的片段共 {summary_data.get('current_count', 0)} 条，"
                        "前序结果已安全落盘。您可确认放行继续后台运行 DB3，或在上方收紧阈值后重筛。"
                    )
                    if st.button("确认全量继续后台跑 DB3（快速排他模式）", key="ag_resume_db3_btn", type="primary"):
                        _launch_quick_resume(summary_data, "confirm_db3")
                        st.rerun()

                elif halt_reason == "zero_candidates" and bneck in {"db2", "db3"} and cp_fasta:
                    st.warning(
                        f"在 {bneck.upper()} 排他阶段保留片段为 0 条（前序已落盘可复用）。"
                        "若局部短命中占比较高，可一键提高覆盖率门槛直接从本层断点续跑，无需重跑前序步骤："
                    )
                    if st.button(f"提高 {bneck.upper()} 覆盖率至 50% 并从本层断点续跑", key="ag_resume_cov50_btn", type="primary"):
                        _launch_quick_resume(summary_data, "relax_exclusion_cov50")
                        st.rerun()

                elif bneck == "primer" and cp_fasta and not halt_reason:
                    st.warning("已筛出候选靶标区域，但当前 Primer3 参数下未找到合格引物。可放宽产物长度与 Tm 范围直接从靶标文件续跑：")
                    if st.button("放宽产物与 Tm 范围并重新设计引物", key="ag_resume_primer_btn", type="primary"):
                        _launch_quick_resume(summary_data, "relax_primer")
                        st.rerun()

                _render_funnel_table(summary_data)

        # 下区：结果预览下载 + AI 客观评估报告
        summary_file = active_dir / "summary.json"
        if summary_file.is_file():
            summary_data = json.loads(summary_file.read_text(encoding="utf-8"))
            res_left, res_right = st.columns([7, 5], gap="medium")

            with res_left:
                with st.container(key="ag_card_results"):
                    run_pri = summary_data.get("parameters", {}).get("run_primer_design", True)
                    title_txt = "候选靶标与引物探针结果" if run_pri else "合并后的候选靶标区域"
                    st.markdown(f"**{title_txt}**")

                    primers_csv = active_dir / "primers.csv"
                    coords_csv = active_dir / "candidates_坐标.csv"
                    if primers_csv.is_file():
                        with primers_csv.open(encoding="utf-8-sig") as f:
                            p_rows = list(csv.DictReader(f))
                        if p_rows:
                            st.dataframe(p_rows[:200], hide_index=True, use_container_width=True)
                        else:
                            st.caption("当前条件下未生成引物记录。")
                    elif coords_csv.is_file():
                        with coords_csv.open(encoding="utf-8-sig") as f:
                            c_rows = list(csv.DictReader(f))
                        if c_rows:
                            st.dataframe(c_rows[:200], hide_index=True, use_container_width=True)
                    elif summary_data.get("halt_reason") == "zero_candidates":
                        b_stage = summary_data.get("bottleneck_stage", "")
                        diag = summary_data.get("stages", {}).get(b_stage, {}).get("diagnostics") or {}
                        if diag.get("rejected_total"):
                            rt = diag["rejected_total"]
                            diag_rows = [
                                {"剔除诊断维度": "总剔除片段数", "数量": f"{rt} 条"},
                                {"剔除诊断维度": "局部短命中（比对长度 < 250 bp）", "数量": f"{diag.get('short_alignment_lt250', 0)} 条"},
                                {"剔除诊断维度": "低覆盖命中（单次覆盖率 < 50%）", "数量": f"{diag.get('low_coverage_lt50', 0)} 条"},
                                {"剔除诊断维度": "中等相似度（一致性 < 90%）", "数量": f"{diag.get('moderate_identity_lt90', 0)} 条"},
                                {"剔除诊断维度": "高相似全长命中（≥95%, 覆盖≥80%）", "数量": f"{diag.get('high_full_hit_ge95_cov80', 0)} 条"},
                            ]
                            st.dataframe(diag_rows, hide_index=True, use_container_width=True)
                        else:
                            st.caption("当前筛选条件下无剩余候选片段，请参考右侧诊断建议调整参数。")

                    # 下载按钮组（仅展示实际生成且 <= 20MB 的结果文件）
                    dl_candidates = [
                        active_dir / "primers.csv",
                        active_dir / "candidates.fasta",
                        active_dir / "candidates_坐标.csv",
                        active_dir / "summary.json",
                        active_dir / "db1_common_筛选明细.csv",
                        active_dir / "db2_filtered_筛选明细.csv",
                        active_dir / "db3_specific_筛选明细.csv",
                    ]
                    existing_dls = [p for p in dl_candidates if p.is_file() and p.stat().st_size <= 20_000_000]
                    if existing_dls:
                        dl_cols = st.columns(min(4, len(existing_dls)))
                        for idx, fp in enumerate(existing_dls):
                            dl_cols[idx % len(dl_cols)].download_button(
                                f"下载 {fp.name}",
                                fp.read_bytes(),
                                file_name=fp.name,
                                key=f"ag_dl_{active_dir.name}_{fp.name}",
                            )

            with res_right:
                with st.container(key="ag_report_box"):
                    rp_c1, rp_c2 = st.columns([3, 2])
                    rp_c1.markdown("**AI 客观评估报告**")
                    report_file = active_dir / "report.md"
                    if report_file.is_file():
                        rp_c2.download_button(
                            "下载 report.md",
                            report_file.read_bytes(),
                            file_name=f"{active_dir.name}_report.md",
                            key=f"ag_dl_rep_{active_dir.name}",
                        )
                        st.markdown(report_file.read_text(encoding="utf-8"))
                    st.caption("说明：报告仅基于本地 summary.json 脱敏统计数值生成，原始序列与数据库均保留在本地。")


# -------------------- TAB 2: 分步手动分析（完整保留 01–04 四节点） --------------------
with tab_manual:
    st.markdown(
        '<div class="flow"><span>01 参考序列切割</span>→<span>02 核酸数据库构建</span>→'
        "<span>03 比对与筛选</span>→<span>04 区域合并与引物设计</span></div>",
        unsafe_allow_html=True,
    )
    hint, example = st.columns([4, 1])
    hint.caption("每个节点独立运行。已有片段或数据库时，可直接填写节点 03 或节点 04。")
    example.button("填入示例路径", on_click=fill_demo)
    if st.session_state.get("demo_error"):
        st.error(st.session_state["demo_error"])

    with st.container(key="node_split"):
        heading("01", "切割参考基因组", "按长度和步长产生片段。已有片段可以直接用于节点 03。")
        with st.form("split_form"):
            source = st.text_input("参考 FASTA 输入路径", key="split_input", placeholder="/data/reference.fasta")
            c1, c2 = st.columns([2, 1])
            output = c1.text_input("输出目录", key="split_output", placeholder="/data/results")
            name = c2.text_input("结果文件名", value=None, key="split_name")
            c1, c2 = st.columns(2)
            window = c1.number_input("切割长度（bp）", min_value=1, value=None, step=1, key="split_window")
            step = c2.number_input("步长（bp）", min_value=1, value=None, step=1, key="split_step")
            clicked = st.form_submit_button("切割参考序列", type="primary")
        if clicked:
            start("split", dict(input=source, output=output, name=name, window=window, step=step))
        result_panel("split", output)

    with st.container(key="node_build"):
        heading("02", "构建核酸数据库", "同一个建库工具用于任意基因组集合。已有数据库可直接填到节点 03。")
        with st.form("build_form"):
            source = st.text_input("基因组目录或 FASTA 文件输入路径", key="build_input", placeholder="/data/genomes")
            c1, c2 = st.columns([2, 1])
            output = c1.text_input("输出目录", key="build_output", placeholder="/data/databases")
            name = c2.text_input("数据库名称（不带扩展名）", value=None, key="build_name")
            with st.expander("建库选项"):
                exclude = st.checkbox("排除标题中含 plasmid 的记录", value=False)
                st.caption("每份 FASTA 视为一份基因组。目标菌可按研究需要排除已标注质粒，非目标背景库通常保留。")
            clicked = st.form_submit_button("构建数据库", type="primary")
        if clicked:
            start("build", dict(input=source, output=output, name=name, exclude_plasmid=exclude))
        result_panel("build", output)

    with st.container(key="node_compare"):
        heading("03", "比对与筛选", "指定已有片段和数据库，按同一套工具完成不同筛选。")
        options = {
            "保留无合格命中的片段": "absent",
            "保留有合格命中的片段": "present",
            "保留所有基因组均命中的片段": "common",
        }
        choice = st.selectbox("筛选方式", list(options), key="policy", index=None)
        policy = options.get(choice, "absent")
        if choice is None:
            st.info("请先选择一种筛选方式，再开始比对。")
        st.caption({
            "absent": "可用于排除近缘菌或背景菌中出现的片段。",
            "present": "至少有一个满足参数的命中就保留。",
            "common": "每份目标基因组至少有一个合格命中，同一基因组的重复命中只算一次。需使用节点 02 构建的库。",
        }[policy])
        with st.form("compare_form"):
            source = st.text_input("待比对 FASTA 输入路径", key="compare_input", placeholder="/data/results/reference_chunks.fasta")
            database = st.text_input(
                "已有数据库前缀",
                key="compare_db",
                placeholder="/data/databases/genome_db",
                help="填到库名，例如 genome_db；后面的 .nhr、.nin 等文件后缀省略。",
            )
            c1, c2 = st.columns([2, 1])
            output = c1.text_input("输出目录", key="compare_output", placeholder="/data/results")
            name = c2.text_input("保留片段文件名", value=None, key="compare_name")
            defaults = {
                "absent": (0.0, 0.0, 1, "1e-5"),
                "present": (80.0, 0.0, 100, "1e-5"),
                "common": (99.0, 99.0, 100, "1e-200"),
            }[policy]
            with st.expander("比对参数", expanded=True):
                c1, c2 = st.columns(2)
                identity = c1.number_input("最低一致性（%）", min_value=0.0, max_value=100.0,
                                           value=defaults[0], key="identity_" + policy)
                coverage = c2.number_input("最低单次覆盖率（%）", min_value=0.0, max_value=100.0,
                                           value=defaults[1], key="coverage_" + policy)
                c1, c2, c3 = st.columns([1, 1, 1])
                min_length = c1.number_input("最小比对长度（bp）", min_value=1, value=defaults[2], step=1,
                                             key="length_" + policy)
                evalue = c2.text_input("最高 E-value", value=defaults[3], key="evalue_" + policy)
                threads = c3.number_input("线程数", min_value=1, value=4, step=1)
            with st.expander("可选输出", expanded=False):
                export_csv = st.checkbox("导出筛选明细 CSV（表格）", value=False)
                export_raw = st.checkbox("保留原始 BLAST 命中表 TSV", value=False)
                export_rejected = st.checkbox("另存未保留片段 FASTA", value=False)
                st.caption("默认仅输出保留片段 FASTA。正式研究需要复核命中证据时，可勾选明细或原始表。")
            clicked = st.form_submit_button("开始比对并筛选", type="primary", disabled=choice is None)
        if clicked:
            try:
                config = dict(
                    input=source, db=database, output=output, name=name, policy=policy,
                    identity=identity, coverage=coverage, min_length=min_length,
                    evalue=float(evalue), threads=threads, export_csv=export_csv,
                    export_raw=export_raw, export_rejected=export_rejected,
                )
                start("compare", config)
            except ValueError:
                st.error("E-value 请填写数字，例如 1e-5。")
        result_panel("compare", output)

    with st.container(key="node_primer"):
        heading("04", "候选区域合并与引物探针设计（Primer3）",
                "自动合并重叠滑窗片段，并调用与网页端同源的 Primer3 引擎批量设计 qPCR 引物与 TaqMan 探针。")
        with st.form("primer_form"):
            source = st.text_input("候选靶标 FASTA 输入路径", key="primer_input",
                                   placeholder="/data/results/specific.fasta")
            c1, c2 = st.columns([2, 1])
            output = c1.text_input("输出目录", key="primer_output", placeholder="/data/results")
            name = c2.text_input("引物结果文件名（CSV）", value=None, key="primer_name")
            o1, o2, o3 = st.columns(3)
            merge_overlaps = o1.checkbox("自动合并重叠滑窗片段", value=True,
                                         help="根据节点 01 生成的坐标将相邻或重叠片段拼接为连续候选区域。")
            pick_probe = o2.checkbox("同时设计 TaqMan 探针", value=True,
                                     help="取消勾选时仅设计常规 qPCR 上下游引物。")
            export_merged = o3.checkbox("同步导出候选区域 FASTA", value=True,
                                        help="便于将合并后的完整靶标序列导入网页端 Primer3 或 Primer-BLAST 复核。")
            with st.expander("Primer3 常用参数（其余默认沿用官方标准）", expanded=True):
                c1, c2, c3, c4 = st.columns(4)
                product_min = c1.number_input("最小产物长度（bp）", min_value=40, value=80, step=10)
                product_max = c2.number_input("最大产物长度（bp）", min_value=50, value=200, step=10)
                primer_min_size = c3.number_input("最短引物（bp）", min_value=12, max_value=35, value=18, step=1)
                primer_max_size = c4.number_input("最长引物（bp）", min_value=15, max_value=40, value=25, step=1)
                c1, c2, c3, c4 = st.columns(4)
                tm_min = c1.number_input("引物最低 Tm（℃）", min_value=40.0, max_value=80.0, value=58.0, step=0.5)
                tm_max = c2.number_input("引物最高 Tm（℃）", min_value=40.0, max_value=85.0, value=62.0, step=0.5)
                gc_min = c3.number_input("引物最低 GC（%）", min_value=10.0, max_value=90.0, value=40.0, step=5.0)
                gc_max = c4.number_input("引物最高 GC（%）", min_value=10.0, max_value=95.0, value=60.0, step=5.0)
                c1, c2, c3 = st.columns(3)
                probe_tm_min = c1.number_input("探针最低 Tm（℃）", min_value=45.0, max_value=85.0, value=66.0, step=0.5)
                probe_tm_max = c2.number_input("探针最高 Tm（℃）", min_value=45.0, max_value=90.0, value=72.0, step=0.5)
                num_return = c3.number_input("每条靶标返回引物组数", min_value=1, max_value=20, value=3, step=1)
            clicked = st.form_submit_button("开始设计引物与探针", type="primary")
        if clicked:
            config = dict(
                input=source, output=output, name=name,
                merge_overlaps=merge_overlaps, pick_probe=pick_probe, export_merged=export_merged,
                product_min=int(product_min), product_max=int(product_max),
                primer_min_size=int(primer_min_size), primer_max_size=int(primer_max_size),
                tm_min=float(tm_min), tm_max=float(tm_max),
                gc_min=float(gc_min), gc_max=float(gc_max),
                probe_tm_min=float(probe_tm_min), probe_tm_max=float(probe_tm_max),
                num_return=int(num_return),
            )
            start("primer", config)
        result_panel("primer", output)

st.markdown(
    '<div class="footnote">特异性靶标挖掘与引物设计平台 · 本机文件 · 确定性计算引擎 · 可复核结果</div>',
    unsafe_allow_html=True,
)
