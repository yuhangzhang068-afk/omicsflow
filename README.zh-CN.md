# OmicsFlow（中文说明）

**一条命令把 bulk RNA-seq 计数矩阵变成可直接交付的结果包**：编号目录、每级目录带校验值的 readme、
可折叠的目录树页面、单文件中文报告——不需要 Docker。

```bash
uv venv --python 3.13 .venv                                  # 1. 建环境
uv pip install --python .venv/bin/python -e .                # 2. 安装（版本钉在 pyproject.toml）
.venv/bin/omicsflow demo --out deliverables/demo              # 3. 数据 → 设计 → 差异 → 富集 → 交付包 → 报告
```

第三条命令每步打印一行，最后打印交付目录树：

```
[1/7] 演示数据 … 完成（耗时 0.00 秒）；4 个文件校验通过（SRP254919）
[2/7] 实验设计 … 完成（耗时 0.00 秒）；6 个样本，1 个对比（hND6 vs mCherry）
[3/7] 差异分析 … 完成（耗时 2.29 秒）；pydeseq2 0.7.0，1000 个基因，显著 5 个（padj < 0.1）
[4/7] 基因集富集 … 完成（耗时 0.12 秒）；检验 3 个基因集，FDR < 0.25 的 1 个
[5/7] 交付目录 … 完成（耗时 0.00 秒）；deliverables/demo，共 14 个文件
[6/7] 中文报告 … 完成（耗时 0.02 秒）；6.Report/report.html（345.6 KB）
[7/7] 目录树与校验 … 完成（耗时 0.00 秒）；每级 readme.txt 含逐文件 sha256
```

它写出的交付包（真实输出；磁盘上 24 个文件 = 14 个结果文件 + 7 份 `readme.txt`
+ `delivery.json` + `result_tree.html`，共 1.0 MB）：

```
demo/
├── 0.SupFile/  补充文件（3 个文件，593 B）
│     inputs/contrasts.yaml        对比定义（与 nf-core/differentialabundance 同形）
│     inputs/design.yaml           实验设计声明
│     inputs/observations.tsv      样本信息表（按样本 ID 去重）
│     readme.txt
├── 1.QC/  质控（0 个文件，0 B）           ← 演示包没有上游质控结果，见"限制"
├── 2.Mapping/  比对（0 个文件，0 B）
├── 3.Quant/  定量（0 个文件，0 B）
├── 4.Differential/  差异分析（8 个文件，612.8 KB）
│     differential/treatment_mCherry_hND6.tsv   gene_id … padj（1,000 行）
│     engine.json                               引擎、参数、输入输出校验值
│     normalised_counts.tsv, vst_counts.tsv
│     plots/  pca.png · sample_distance.png · volcano.png · ma.png
│     readme.txt
├── 5.Enrichment/  富集（3 个文件，21.7 KB）
│     enrichment/treatment_mCherry_hND6_gsea.tsv, enrichment.json, plots/…_enrichment.png
│     readme.txt
├── 6.Report/  报告（1 个文件，345.6 KB）
│     report.html                               单文件，图片 base64 内嵌，零外链
│     readme.txt
├── result_tree.html                            可折叠的目录树页面
└── delivery.json                               机器可读的清单：每级目录、文件数、字节数
```

![报告第 1 屏](docs/images/report_1.png)

报告其余部分：[火山图、Top 基因表、PCA](docs/images/report_2.png) ·
[富集与方法](docs/images/report_3.png) · [可复现记录](docs/images/report_4.png)。

English version: [README.md](README.md).

## 已核实的事实

| 项 | 状态 | 依据 |
|---|---|---|
| `nf-core/rnaseq` 3.28.0 在 Apple Silicon 上用 arm64 原生镜像可跑通 | **实测** | 3 次成功运行；26 个 arm64 + 3 个 amd64 镜像，见 [docs/BENCHMARK_DAY1.md](docs/BENCHMARK_DAY1.md) |
| 镜像与数据都在本地时，最快的上游端到端耗时 | **实测** | 墙钟 4m50s，234 个任务，0 失败 |
| 一次完整上游运行的产出大小 | **实测** | `pipeline_out` 69 MB（1,047 个文件） |
| rnaseq 全套镜像占用 | **实测** | 29 个镜像，虚拟机内 28.35 GB（虚拟机磁盘 40 GiB） |
| 干净克隆里只靠上面三条命令跑通 `omicsflow demo` | **实测** | 7 步、交付包 14 个文件、53 个单测全过 |
| 演示矩阵上的差异分析（PyDESeq2 0.7.0） | **实测** | 1,000 基因 × 6 样本，显著 5 个（padj < 0.1），2.3 秒 |
| 离线基因集富集（gseapy 1.3.2 prerank，本地 GMT） | **实测** | 50 个基因集里检验 3 个，FDR < 0.25 的 1 个，0.12 秒，屏蔽 socket 后结果一致 |
| 交付映射规则对真实 Day-1 `pipeline_out` | **实测** | 1,047 个文件全部归类，0 个未归类（只读核对） |
| 交付映射规则对合成夹具（走复制路径） | **实测** | `tests/fixtures/rnaseq_day1/`：1.QC 10 / 2.Mapping 5 / 3.Quant 9 / 0.SupFile 3 |
| 单文件中文报告 | **实测** | 345.6 KB，5 张 base64 图，0 个外部引用，用无头 Chrome 逐屏看过 |
| nf-core/differentialabundance 作为可选引擎 | **未运行** | 需要 Docker 与 amd64 镜像；`--engine da` 直接拒绝；受门 G2 约束 |
| 单次运行 `work/` 目录大小 | **未实测** | 第 1 天的 `work/` 已全部删除 |
| 从零拉镜像到成功运行的耗时 | **未实测** | 第 1 天没有"既冷启动又成功"的运行 |
| "20 分钟""单次 10 GB"两个口径 | **未验证** | 目前没有测量支撑 |
| nf-prov 溯源配置 | **未验证** | `workflows/config/provenance.config` 已提供（BCO + Workflow Run RO-Crate，nf-prov 1.7.0）；Nextflow 26.04.9 能无告警解析并解析出该插件，但从未用于真实运行（要重跑一次完整 rnaseq） |
| 持续集成 | **未验证** | 没有跑过任何 CI |

## 架构

```mermaid
flowchart TB
  subgraph L0["输入层（我们生成）"]
    D["design.yaml<br/>实验设计声明"]
    SS["samplesheet.csv<br/>样本表"]
    O["observations.tsv<br/>样本信息表"]
    CT["contrasts.yaml<br/>对比定义"]
    D --> O
    D --> CT
    SS --> O
  end

  subgraph L1["上游（借用）nf-core/rnaseq 3.28.0"]
    RN["比对 / 定量 / QC<br/>+ 自带 MultiQC"]
  end

  subgraph L2["下游（默认借用）PyDESeq2 0.7.0 + gseapy 1.3.2"]
    DE["DESeq2 差异分析<br/>本地 GMT 离线 GSEA"]
  end

  subgraph L2b["下游（可选，门 G2 之后）nf-core/differentialabundance 2.0.0"]
    DA["DESeq2 差异<br/>+ 本地 GSEA"]
  end

  subgraph L3["溯源（借用）"]
    PROV["nf-prov 1.7.x 插件<br/>BCO + Workflow Run RO-Crate"]
  end

  subgraph L4["我们自己的代码"]
    CLI["一键命令 omicsflow"]
    MAP["交付目录映射<br/>0.SupFile … 6.Report"]
    RD["每级 readme.txt"]
    TREE["result_tree.html"]
    ZH["中文报告层（Jinja2 单文件）"]
    STD["结果标准化接口<br/>计数矩阵 / 样本信息表 / 差异结果表"]
  end

  CLI --> RN
  CLI --> DE
  CLI -.->|"--engine da"| DA
  SS --> RN
  O --> DE
  CT --> DE
  RN -->|"salmon.merged.gene_counts_length_scaled.tsv"| DE
  RN --> MAP
  DE --> MAP
  DA --> MAP
  RN --> STD
  DE --> STD
  DA --> STD
  PROV -.->|"配置挂载，不改流程脚本"| RN
  PROV -.-> DA
  MAP --> RD
  RD --> TREE
  MAP --> ZH
```

交付层与报告层只读标准化结果列（`gene_id, gene_name, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj`），
所以不关心是哪个引擎算的。变更理由见 [docs/ARCHITECTURE_DRAFT.md](docs/ARCHITECTURE_DRAFT.md) §7。

## 借用件（Built on）

| 组件 | 版本 | 许可证 | 我们的角色 |
|---|---|---|---|
| [nf-core/rnaseq](https://github.com/nf-core/rnaseq) | 3.28.0 | MIT | 上游比对/定量/质控；我们只提供 `scripts/nf`、`workflows/run_nfcore.sh` 与资源上限配置 |
| [nf-core/differentialabundance](https://github.com/nf-core/differentialabundance) | 2.0.0 | MIT | 可选引擎，**还没跑过**；我们生成它的三个输入文件 |
| [nf-prov](https://github.com/nextflow-io/nf-prov) | 1.7.0 | Apache-2.0 | 溯源（BCO + Workflow Run RO-Crate）；只给配置，端到端未验证 |
| [PyDESeq2](https://github.com/scverse/PyDESeq2) | 0.7.0 | MIT | 默认差异分析引擎 |
| [gseapy](https://github.com/zqfang/GSEApy) | 1.3.2 | BSD-3-Clause | 本地 GMT 的离线 prerank GSEA |
| [Jinja2](https://github.com/pallets/jinja) | 3.1.6 | BSD-3-Clause | 报告与目录树模板 |
| [matplotlib](https://github.com/matplotlib/matplotlib) | 3.11.2 | matplotlib 许可 | PCA、样本距离、火山图、MA 图、富集条形图（色盲友好的 Okabe-Ito 配色） |
| MultiQC | 1.35 | GPL-3.0-or-later | 只作为 rnaseq 上游自带报告；我们不复制也不调用 |
| Nextflow | 26.04.9 | Apache-2.0 | 流程引擎，由 `scripts/nf` 钉版本 |

**我们自己写的部分**（包本体加报告模板，约 2,300 行）：`omicsflow` 命令行（`init` / `prepare` / `differential` /
`enrichment` / `deliver` / `report` / `demo`）、`design.yaml` 中文问答、按样本 ID 去重的输入生成器、
`0.SupFile … 6.Report` 交付映射、每级 `readme.txt`、`result_tree.html`、中文报告层。
完整登记表（版本、许可证、校验值）见 [docs/THIRD_PARTY.md](docs/THIRD_PARTY.md)；为什么选它们见
[docs/research/BORROW_LIST_M1.md](docs/research/BORROW_LIST_M1.md)。

## 限制（用之前请先读）

- **上游流程只在官方酵母测试 profile 上实测过**（124 个基因、5 个样本，n=2/2/1）——能证明跑得通，
  不足以做生物学结论。真实的人或小鼠索引需要的内存超过这台 16 GB 笔记本的上限。
- **演示包的 `1.QC`、`2.Mapping`、`3.Quant` 是空的**：演示从计数矩阵开始，没有上游文件可映射。
  映射规则对真实 Day-1 `pipeline_out` 做过只读核对、对合成夹具走过复制路径，但**没有**对真实
  rnaseq 输出真的跑一遍 `omicsflow deliver`。
- **演示矩阵不是生物学结果。** 它是 `nf-core/test-datasets` 里公开小鼠数据（SRA SRP254919 /
  GEO GSE147920）按覆盖度取前 1000 个基因的子集；数据本身的许可没核实到，只用于演示。
  因为是 length-scaled 计数，分析前先取整（6,000 格里 790 格非整数）——与 nf-core
  `deseq2/differential` 模块的做法相同。只有 1,000 个基因时，50 个 Hallmark 基因集里有 47 个
  低于 `min_size = 10`，不会进入检验。
- **报告不写生物学结论。** 只陈述数字，留"请在此补充生物学解读"占位段给分析者。表格排序是几行内联
  JS，已确认自包含，但没有在浏览器里点过；打印样式没有出 PDF 核对。
- **nf-core/differentialabundance 那条路没实现**：需要 Docker 与 amd64 镜像（rnaseq 全套 28 GB，
  DA 全是 amd64）。`--engine da` 会直接拒绝并说明原因。
- **溯源配置（`workflows/config/provenance.config`）已提供但未验证**：它让 nf-prov 1.7.0 输出 BCO 与
  Workflow Run RO-Crate。Nextflow 26.04.9 能无告警解析该文件并解析出钉住的插件版本，但没有任何真实运行用过它——
  那需要 28 GB 的 rnaseq 镜像。联系人字段（agent、organization）故意留空，因为要填个人信息；
  请用不入库的本地覆盖文件提供。
- **没有 CI**；早期笔记里的"20 分钟 / 单次 10 GB"没有任何测量支撑。
- 新环境里第一次运行约 60 秒（编译与字体缓存），之后 demo 约 3 秒。

## 仓库结构

```
omicsflow/                     包本体：cli、inputs、engine、enrichment、plots、deliver、report、demo
  datasets/demo/               4 个演示文件（56.8 KB）+ 带 sha256 的 demo_registry.json
  datasets/fetch_demo_data.py  按钉住的提交哈希下载演示文件
  templates/report.html.j2     单文件中文报告模板
tests/                         53 个单测 + 夹具（含合成 rnaseq_day1 目录树）
scripts/precommit_check.py     提交门禁：无 /Users/ 路径、无邮箱、无令牌、无 >2 MB 文件
scripts/nf、scripts/summarise_run.py、workflows/   第 1 天的上游运行器与配置
docs/ARCHITECTURE_DRAFT.md     架构草图与 §7 变更（PyDESeq2 默认、DA 可选）
docs/BENCHMARK_DAY1.md         第 1 天实测数字，含没能测到的项
docs/DATASETS.md               测试数据：来源、许可证、校验值
docs/THIRD_PARTY.md            每个借用件的版本与许可证
docs/ROADMAP.md                范围、后续线、本机跑不了的东西
docs/research/                 借鉴调研
```

## 运行第 1 天的上游部分

```bash
# 1. 下载并校验官方测试数据（22 个文件，30.6 MB，不涉及容器）
python3 -I omicsflow/datasets/fetch_testdata.py .omicsflow/testdata

# 2. 跑上游流程，并记录耗时、内存、镜像与 trace
workflows/run_nfcore.sh my_label test,docker,arm64 \
  --input <samplesheet> --fasta <genome.fasta> --gtf <genes.gtf.gz> ...

# 3. 汇总一次运行
python3 scripts/summarise_run.py runs/my_label
```

注意：

- 第 2 步在镜像不在本地时会拉全套镜像（容器虚拟机内约 **28 GB**）。先查空闲空间：宿主机空闲低于 20 GiB 时脚本拒绝启动，
  低于 30 GiB 时告警。
- 脚本**不会**启动、停止或修改虚拟机；colima profile 不存在就报错提示。
- 官方测试数据的本地 samplesheet 不入库（它含本机路径），改为运行时生成。

## 实测环境

Apple M5（arm64）、16 GB 内存、macOS 27.2.1；colima profile `omicsflow`（8 核、8 GiB、40 GiB 磁盘，vz + Rosetta）；
Docker client 29.10.1 / server 29.5.2；Java 26.0.1；Nextflow 26.04.9；R 4.6.1；OmicsFlow 包用 `.venv` 里的 Python 3.13.9。
容器虚拟机很小，所以 `workflows/config/laptop_resources.config` 把 nf-core 的内存档位压到 6 GB；
不压的话流程会死在 `BBMAP_BBSPLIT`（它要 12 GB 的 Java 堆）。

## 许可证

MIT，© 2026 Zhang Yuhang（张宇航）。见 [LICENSE](LICENSE)。
