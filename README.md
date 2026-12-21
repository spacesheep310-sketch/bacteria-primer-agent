# Specific Target Mining & qPCR Primer Design Workbench

![Python](https://img.shields.io/badge/Python-3.11%2B-3776AB?logo=python&logoColor=white)
![Streamlit](https://img.shields.io/badge/Streamlit-1.41%2B-FF4B4B?logo=streamlit&logoColor=white)
![BLAST+](https://img.shields.io/badge/NCBI-BLAST%2B-1E4E8C)
![LangGraph](https://img.shields.io/badge/Orchestration-LangGraph-1C3C3C)
![Primer3](https://img.shields.io/badge/Primer%20Design-primer3--py-2E6F40)

面向细菌全基因组分子诊断的本地化**特异性靶标挖掘与 TaqMan qPCR 引物探针设计平台**。软件部署于 Linux 环境，通过浏览器远程访问，在同一 Web 界面内集成 **AI 智能体一键编排模式（Tab 1）** 与 **分步手动分析模式（Tab 2）**，兼顾操作便捷性、参数可控性与原始基因组数据的本地隐私安全。

---

## 核心特性

- **双模式协同（Dual-Tab）**：
  - **Tab 1 · AI 智能体一键分析**：基于 LangGraph 状态图编排，支持通过自然语言描述分析任务，自动提取结构化 JSON 配置并经人工确认后一键执行全流程。
  - **Tab 2 · 分步手动分析**：提供 01 切割、02 建库、03 比对筛选、04 区域合并与 Primer3 引物设计四个独立模块，支持按需单步运行或复用已有中间文件跳步复算。
- **全基因组无先验挖掘与三级本地过滤**：通过滑窗切分参考基因组，依次经 **DB1 种内保守库（`common`）**、**DB2 近缘属干扰库（`absent`）** 与 **DB3 广泛背景库（`absent`）** 筛选，自动拼接重叠区域并调用 `primer3-py` 批量设计 qPCR 引物与 TaqMan 探针。
- **严格的数据隐私与防幻觉边界**：
  - 所有基因组 FASTA、BLAST 数据库、比对计算与引物设计全程在本地 Linux 执行；
  - 外部大语言模型（LLM）仅用于入口自然语言参数解析与出口统计摘要解读，**原始 DNA 序列与引物碱基串绝不发送至任何外部接口**；
  - 未配置 API Key 时自动切换至本地规则解析与确定性报告模板，支持完全离线运行。
- **面向真实大规模基因组的鲁棒性设计**：
  - **零候选自动短路与断点续跑**：任意筛选层筛余为 0 时自动中止下游计算，统计剔除片段的相似度/覆盖率分布并输出调参建议，支持复用已落盘的中间结果从指定阶段续跑；
  - **DB3 快速排他优化与算力保护闸门**：默认严格排他模式下自动限制 `max_target_seqs=5` 以显著降低大库 I/O 开销，待比对片段超阈值时自动暂停等待确认；
  - **独立后台进程与任务接回**：长耗时任务由后台守护进程执行，关闭浏览器或断开 SSH 不中断计算，重新打开页面可随时恢复查看进度与结果。

---

## 系统架构与运行流程

![Platform Architecture and Dual-Mode Workflow](docs/workflow.png)

---

## 界面预览

### Tab 1 · AI 智能体一键分析

![AI-Agent One-Click Analysis UI](docs/agent_ui.png)

### Tab 2 · 分步手动分析

![Step-by-Step Manual Analysis UI](docs/manual_ui.png)

---

## 快速开始

### 1. 环境要求

- **操作系统**：Linux（推荐 Ubuntu / CentOS / Rocky Linux）
- **核心依赖**：Python ≥ 3.11、NCBI BLAST+（`makeblastdb` / `blastn`）、Streamlit ≥ 1.41、`primer3-py`、`langgraph`

### 2. 克隆仓库并安装环境

```bash
git clone <your-repository-url>
cd <repository-folder>

# 方式一：使用 Conda 一键创建完整环境（推荐）
conda env create -f environment.yml
conda activate thesis-agent
```

若已有包含 `streamlit` 与 `blast` 的 Python ≥ 3.11 Conda 环境，可直接增量安装智能体依赖：

```bash
# 建议先通过 conda-forge 安装预编译版 tiktoken，避免无 Rust 编译器环境编译失败
conda install -c conda-forge tiktoken -y
pip install --upgrade pip
pip install -r requirements-agent.txt
```

### 3. 配置大模型 API（可选，支持完全离线运行）

复制配置模板并填写兼容的 LLM 接口信息（`.env` 已被 `.gitignore` 忽略，请勿提交真实密钥）：

```bash
cp .env.example .env
```

编辑 `.env`：

```ini
# 支持任意兼容 OpenAI Chat Completions 协议的服务或 DeepSeek 接口
MODEL_PROVIDER=openai_compatible   # 可选: openai_compatible | deepseek
MODEL_BASE_URL=https://api.example.com/v1
MODEL_NAME=your-model-name
MODEL_API_KEY=your-api-key-here
```

> **离线说明**：如果不配置 `.env` 或服务器无外网访问权限，系统会自动回退至本地规则解析与确定性报告模板，所有本地 BLAST+ 与 Primer3 功能均可正常使用。

### 4. 启动服务与远程访问

```bash
python -m streamlit run app.py --server.address 127.0.0.1 --server.port 8502
```

在本地电脑终端建立 SSH 端口转发后，于浏览器访问 `http://127.0.0.1:8502`：

```bash
ssh -L 8502:127.0.0.1:8502 <user>@<server-host>
```

> 需在关闭终端后长期运行服务时，可使用 `nohup`、`tmux` 或 `screen` 启动 Streamlit 进程。

### 5. 使用内置 Demo 快速验证

仓库自带最小可运行教学数据集 `demo/`（含 `reference.fasta`、`targets/` 与 `background.fasta`）：

1. 打开网页，在 **Tab 1（AI 智能体一键分析）** 点击 **「填入 Demo 示例」**；
2. 核对右侧 **「解析参数预览（JSON）」** 显示 **「校验通过」** 后，点击 **「确认参数并启动分析」**；
3. 点击顶部 **「刷新后台进度」**，数秒内即可完成全链路运行（初始 `3` 条滑窗 → DB1 保留 `2` 条 → DB3 保留 `1` 条 → 合并 `1` 个 500 bp 靶标 → 产出 `3` 组 TaqMan 引物探针与运行分析报告）。

---

## 使用指南

### 模式一：AI 智能体一键分析（Tab 1）

1. **自然语言输入示例**：
   > 任务名设为 target_run1，对参考基因组 `/path/to/reference.fasta` 按 500/100 bp 切窗，经 DB1 种内库 `/path/to/db1_prefix`（或 FASTA 目录）做种内保守筛选，经 DB2 近缘库 `/path/to/db2_prefix` 做近缘排他筛选，经 DB3 背景库 `/path/to/db3_prefix` 做广谱排他，合并重叠区域并设计 TaqMan 引物探针，8 线程，输出到 `/path/to/results`。
2. **数据库路径自动兼容**：DB1 / DB2 / DB3 均支持填写**已构建的 BLAST 数据库前缀**（不含 `.nhr/.nin/.nsq` 后缀）或直接填写**原始 FASTA 目录/文件**（后台自动调用 `makeblastdb` 建库后继续比对）。
3. **人工核对与精细微调**：点击「解析为 JSON 参数」后，可展开折叠面板调整滑窗尺寸、各级筛选阈值、DB3 算力保护上限或 Primer3 热力学参数，确认右侧校验通过后再启动。
4. **零候选断点续跑**：若在 DB2 或 DB3 阶段因近缘同源性过高导致筛余 0 条，平台将自动输出剔除原因分布统计，并支持直接复用已生成的 `db1_common.fasta` 从断点阶段调整参数续跑。

### 模式二：分步手动分析（Tab 2）

Tab 2 包含 4 个相互独立的单步模块，可顺序执行，也可在已有片段或数据库时直接跳至任意模块：

| 模块 | 功能说明 | 主要输出 |
| :--- | :--- | :--- |
| **01 切割参考基因组** | 按自定义窗口与步长切分参考序列并保留染色体起止坐标 | `chunks.fasta` |
| **02 构建核酸数据库** | 批量合并 FASTA 并写入唯一基因组归属编码（支持排除质粒） | `<db_name>.nhr/.nin/.nsq` |
| **03 比对与筛选** | 支持 `common`（种内全命中）、`absent`（近缘/背景排他）与 `present` 策略 | 筛选后 FASTA、筛选明细 CSV |
| **04 区域合并与引物设计** | 自动合并重叠滑窗为连续候选靶标并调用 `primer3-py` 设计 TaqMan 引物探针 | `primers.csv`、候选区域 FASTA |

#### 常用三级筛选参考阈值

| 筛选层级 | 筛选模式 | 最低一致性 | 最低覆盖率 | 最小比对长度 | 最高 E-value |
| :--- | :--- | :---: | :---: | :---: | :---: |
| DB1 种内保守筛选 | `common` | 95%–99% | 95%–99% | 100 bp | `1e-100` ~ `1e-200` |
| DB2 近缘属排他筛选 | `absent` | 80%–90% | 0%–50% | 100–200 bp | `1e-5` |
| DB3 广泛背景严筛 | `absent` | 0% | 0% | 1 bp | `1e-5` |

---

## 输出目录结构

Tab 1 每次运行会在指定输出目录下自动创建独立任务文件夹（同名目录自动递增编号，防止覆盖已有结果）：

```text
<output_dir>/<run_name>/
├── chunks.fasta                 # 参考基因组滑窗切分结果
├── db1_common.fasta             # DB1 种内保守筛选保留片段
├── db2_filtered.fasta           # DB2 近缘排他筛选保留片段
├── db3_specific.fasta           # DB3 背景严筛保留片段（如配置 DB3）
├── *_筛选明细.csv                # 各阶段每条片段的比对命中与保留明细
├── candidates.fasta             # 重叠滑窗合并后的完整候选靶标区域
├── primers.csv                  # Primer3 生成的上下游引物及 TaqMan 探针汇总表
├── summary.json                 # 全流程参数快照、各阶段计数、耗时与诊断统计
├── report.md                    # 流程运行客观分析与调参建议报告
├── databases/                   # 自动建库时存放本地 BLAST 数据库索引
└── .agent_meta/                 # 后台任务状态与追踪元数据（自动脱敏）
```

---

## 项目结构与自动化测试

```text
.
├── app.py                    # Streamlit 双标签页主界面
├── agent_graph.py            # LangGraph 状态机编排、条件短路与断点续跑逻辑
├── agent_worker.py           # Tab 1 后台独立守护进程入口
├── engine.py                 # 底层确定性计算引擎（切窗、建库、BLAST+、合并与 Primer3）
├── worker.py                 # Tab 2 单节点后台进程入口
├── schemas.py                # Pydantic v2 参数规范与前置合法性校验
├── llm_client.py             # LLM 接口适配（DeepSeek / OpenAI 兼容）与密钥脱敏日志
├── ui.css                    # 前端极简蓝白视觉样式
├── .streamlit/config.toml    # Streamlit 主题与运行配置
├── .env.example              # 环境变量配置模板
├── environment.yml           # Conda 完整环境定义
├── requirements-agent.txt    # Python 智能体增量依赖清单
├── demo/                     # 内置最小可运行教学数据集
├── docs/                     # README 架构图与界面预览截图
└── tests/                    # 单元测试与端到端验收测试套件
```

运行完整自动化测试套件：

```bash
python -m unittest discover -s tests -v
```

---

## 声明与开源协议

- **计算结果声明**：本工具输出的候选靶标与 qPCR 引物探针均基于本地基因组数据库比对与 Primer3 热力学预测，在投入正式科研检测或临床诊断应用前，建议结合第三方公共库（如 NCBI Primer-BLAST）复核并开展体外湿实验验证。
- **License**：本项目采用 [MIT License](LICENSE) 开源协议（如尚未添加 `LICENSE` 文件，可在 GitHub 创建仓库时一键生成）。
