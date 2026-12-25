# OmicsFlow（中文说明）

**一条命令把 bulk RNA-seq 计数矩阵变成可直接交付的结果包**：编号目录、每级目录带校验值的 readme、
可折叠的目录树页面、单文件中文报告——不需要 Docker。

```bash
uv venv --python 3.13 .venv                                  # 1. 建环境
uv pip install --python .venv/bin/python -e .                # 2. 安装（版本钉在 pyproject.toml）
.venv/bin/omicsflow demo --out deliverables/demo              # 3. 数据 → 设计 → 差异 → 富集 → 交付包 → 报告

# 0.2.0 扩展命令（全部本地；仅一致性对照/扩增子差异丰度可选调用本机 R）
omicsflow amplicon --table table.tsv --observations obs.tsv --out amplicon_out --skip-da
omicsflow metabolomics --table quant.tsv --observations obs.tsv --out meta_out
omicsflow report --package deliverables/demo --lang zh|en|both
omicsflow templates --out deliverables/templates        # 接单/范围/清单/变更/销毁模板
omicsflow quote --samples 24 --analyses rnaseq,enrichment          # 按可配置费率生成报价草案
omicsflow offline-check --out .cache/offline_check      # 拦截 Python 网络调用并跑 demo + 静态审计
omicsflow gate --registry datasets/gate_registry.json --out .cache/gate --report-dir .  # 公开数据集一键通关
```

## 交付包：矩阵加分组表，一条命令

```bash
omicsflow deliver --matrix counts.tsv --metadata samplesheet.csv --group-column treatment --reference Control --out deliverables/rna_run
omicsflow amplicon --deliver --table table.tsv --observations obs.tsv --taxonomy taxonomy.tsv --reference AFR --target AAM --out deliverables/16s_run
omicsflow joint --raw-dir raw_data --out deliverables/joint_run   # bulk + 单细胞联合分析（需分析环境与 R 包）
python scripts/accept_t1.py      # 三条线在公开数据上的交付验收
```

交付包含编号目录、各层说明、中文报告、数值核对记录和 `MD5.txt`（`md5sum -c MD5.txt`）。
包内 `repro/run.sh` 可用随包输入重跑。改分组或换比较方向时输出到新目录，原包保持不变。
联合分析包不随包分发原始数据：按 `01.RawData/fetch_data.py` 取得后运行 `bash repro/run.sh <原始数据目录>`；
换比较方向加 `--reference T2D`。


第三条命令每步打印一行，然后打印交付目录树，最后——如果
[agent-crosscheck](https://github.com/yuhangzhang068-afk/agent-crosscheck) 恰好克隆在 `.cache/vendor/`
下面——对报告做一次数值核对（见[自动核对](#自动核对用-crosscheck-核对报告自己的数字)）；
没装的话这一步只打印一行提示并跳过：

```
[1/8] 演示数据 … 完成（耗时 0.00 秒）；4 个文件校验通过（SRP254919）
[2/8] 实验设计 … 完成（耗时 0.00 秒）；6 个样本，1 个对比（hND6 vs mCherry）
[3/8] 差异分析 … 完成（耗时 4.73 秒）；pydeseq2 0.7.0，1000 个基因，显著 5 个（padj < 0.1）
[4/8] 基因集富集 … 完成（耗时 0.14 秒）；检验 3 个基因集，FDR < 0.25 的 1 个
[5/8] 交付目录 … 完成（耗时 0.01 秒）；deliverables/demo，共 15 个文件
[6/8] 中文报告 … 完成（耗时 0.02 秒）；6.Report/report.html（454.6 KB）
[7/8] 目录树与校验 … 完成（耗时 0.00 秒）；每级 readme.txt 含逐文件 sha256
[8/8] 数值核对 … 完成（耗时 0.13 秒）；24/24 VERIFIED，0 REFUTED，0 UNVERIFIABLE，0 INVALID；启发式基线 0 条发现；报告已重新渲染
```

它写出的交付包（真实输出；磁盘上 33 个文件 = 24 个结果文件 + 7 份 `readme.txt`
+ `delivery.json` + `result_tree.html`，约 1.3 MB）：

```
demo/
├── 0.SupFile/  补充文件（11 个文件，157.5 KB）
│     inputs/contrasts.yaml        对比定义（与 nf-core/differentialabundance 同形）
│     inputs/design.yaml           实验设计声明
│     inputs/observations.tsv      样本信息表（按样本 ID 去重）
│     crosscheck_pack/             数值核对包：report.md · claims.json · manifest.json · data/*.csv
│     crosscheck_pack/verify_report.json, heuristic_report.json   crosscheck 自己写的两份报告
│     crosscheck_run.json          这一步是否运行、工具版本与提交哈希、退出码
│     readme.txt
├── 1.QC/  质控（0 个文件，0 B）           ← 演示包没有上游质控结果，见"限制"
├── 2.Mapping/  比对（0 个文件，0 B）
├── 3.Quant/  定量（0 个文件，0 B）
├── 4.Differential/  差异分析（9 个文件，692.8 KB）
│     differential/treatment_mCherry_hND6.tsv   gene_id … padj（1,000 行）
│     engine.json                               引擎、参数、输入输出校验值
│     normalised_counts.tsv, vst_counts.tsv
│     plots/  pca.png · sample_distance.png · volcano.png · ma.png · top_genes_heatmap.png
│     readme.txt
├── 5.Enrichment/  富集（3 个文件，21.6 KB）
│     enrichment/treatment_mCherry_hND6_gsea.tsv, enrichment.json, plots/…_enrichment.png
│     readme.txt
├── 6.Report/  报告（1 个文件，454.6 KB）
│     report.html                               单文件，图片 base64 内嵌，零外链
│     readme.txt
├── result_tree.html                            可折叠的目录树页面
└── delivery.json                               机器可读的清单：每级目录、文件数、字节数
```

![报告第 1 屏](docs/images/report_1.png)

报告其余部分：[火山图、Top 基因表、PCA](docs/images/report_2.png) ·
[富集与方法](docs/images/report_3.png) · [可复现记录、数值核对](docs/images/report_4.png)。

English version: [docs/README_FULL.md](docs/README_FULL.md).

## 已核实的事实

| 项 | 状态 | 依据 |
|---|---|---|
| `nf-core/rnaseq` 3.28.0 在 Apple Silicon 上用 arm64 原生镜像可跑通 | **实测** | 3 次成功运行；26 个 arm64 + 3 个 amd64 镜像，见 [docs/BENCHMARK_DAY1.md](docs/BENCHMARK_DAY1.md) |
| 镜像与数据都在本地时，最快的上游端到端耗时 | **实测** | 墙钟 4m50s，234 个任务，0 失败 |
| 一次完整上游运行的产出大小 | **实测** | `pipeline_out` 69 MB（1,047 个文件） |
| rnaseq 全套镜像占用 | **实测** | 29 个镜像，虚拟机内 28.35 GB（虚拟机磁盘 40 GiB） |
| 干净克隆里只靠上面三条命令跑通 `omicsflow demo` | **实测** | 8 步、交付包 33 个文件、95 个单测通过（另有 2 个跳过：需要把 agent-crosscheck 克隆到 `.cache/vendor/`） |
| 报告里的数字与数据文件是否一致，由 agent-crosscheck 0.1.0 核对 | **实测** | 24/24 VERIFIED、退出码 0；篡改两个文件后 2 REFUTED + 1 UNVERIFIABLE、退出码 1（`scripts/tamper_demo.sh`） |
| 演示矩阵上的差异分析（PyDESeq2 0.7.0） | **实测** | 1,000 基因 × 6 样本，显著 5 个（padj < 0.1），2.3 秒 |
| 离线基因集富集（gseapy 1.3.2 prerank，本地 GMT） | **实测** | 50 个基因集里检验 3 个，FDR < 0.25 的 1 个，0.12 秒，屏蔽 socket 后结果一致 |
| 交付映射规则对真实 Day-1 `pipeline_out` | **实测** | 1,047 个文件全部归类，0 个未归类（只读核对） |
| 交付映射规则对合成夹具（走复制路径） | **实测** | `tests/fixtures/rnaseq_day1/`：1.QC 10 / 2.Mapping 5 / 3.Quant 9 / 0.SupFile 3 |
| 单文件中文报告 | **实测** | 454.6 KB，6 张 base64 图（第 6 张是 Top 基因热图），0 个外部引用，用无头 Chrome 逐屏看过 |
| 同一流程在全基因矩阵上的规模表现 | **实测** | 52,636 基因 × 12 样本（`nf-core/test-datasets` 的 featureCounts 矩阵）：全流程 16.06 / 16.67 秒，峰值常驻内存 ≈1.74 / 1.77 GiB，显著 45 个，50 个基因集全部进入检验，报告 518.9 KB，crosscheck 24/24 VERIFIED；见 [docs/BENCHMARK_SCALE.md](docs/BENCHMARK_SCALE.md) |
| 全基因报告的打开速度 | **实测** | 无头 Chrome 整页渲染 0.48–0.70 秒；报告只嵌 Top 20 基因表并链到完整 tsv（全页 65 个 `<tr>`） |
| 设计里加协变量（`design.yaml` 的 `covariates:`） | **实测** | 12 个 WT 样本，把记录里的 `time`（1H/16H）当协变量：引擎公式 `~ time + treatment`，24/24 VERIFIED，15.69 秒；加入 `time` 后显著基因数从 45 变为 949，见 [docs/BENCHMARK_SCALE.md](docs/BENCHMARK_SCALE.md) 第 8 节 |
| 人源 Hallmark 基因集（`--organism human`，MSigDB h.all 2023.2.Hs，CC BY 4.0） | **未验证** | 核对了文件校验和与基因集数；富集只在合成的人源符号排序表上跑过，没在真实人源数据上跑过 |
| 24 样本整体、genotype 对比、batch（b1/b2/b3）当协变量、两个以上协变量 | **未验证** | 只测了 12 个 WT 样本、一个处理对比、一个协变量 |
| 规模实测所用矩阵的底层实验数据许可 | **未核实** | 文件随 `nf-core/test-datasets` 以 MIT 分发；原始实验数据的来源与许可没有说明（登记在 `omicsflow/datasets/scale_registry.json`） |
| nf-core/differentialabundance 作为可选引擎 | **未运行** | 需要 Docker 与 amd64 镜像；`--engine da` 直接拒绝；受门 G2 约束 |
| 单次运行 `work/` 目录大小 | **未实测** | 第 1 天的 `work/` 已全部删除 |
| 从零拉镜像到成功运行的耗时 | **未实测** | 第 1 天没有"既冷启动又成功"的运行 |
| "20 分钟""单次 10 GB"两个口径 | **未验证** | 目前没有测量支撑 |
| nf-prov 溯源配置 | **未验证** | `workflows/config/provenance.config` 已提供（BCO + Workflow Run RO-Crate，nf-prov 1.7.0）；Nextflow 26.04.9 能无告警解析并解析出该插件，但从未用于真实运行（要重跑一次完整 rnaseq） |
| 持续集成 | **未验证** | 没有跑过任何 CI |

## 自动核对：用 crosscheck 核对报告自己的数字

`omicsflow demo` 的第 8 步会在报告旁边写出一个 **crosscheck 产物包**，交给
[agent-crosscheck](https://github.com/yuhangzhang068-afk/agent-crosscheck) 0.1.0（MIT，纯标准库，同一位作者写的）。
crosscheck 是**可选**的：OmicsFlow 从不 import 它，也不依赖它——找不到时这一步只打印一行、报告里写
"未运行"，命令照常以退出码 0 结束。

```mermaid
flowchart LR
  A["OmicsFlow demo"] --> B["6.Report/report.html<br/>给人看的中文报告"]
  A --> C["0.SupFile/crosscheck_pack/<br/>report.md · claims.json · manifest.json · data/*.csv"]
  C --> D["agent-crosscheck verify<br/>确定性核对"]
  D --> E["verify_report.json<br/>+ 报告第 7 节 数值核对"]
  C --> F["heuristic-baseline<br/>规则程序，不是 AI"]
  F --> E
```

包里有什么（真实内容，来自 `deliverables/demo`）：`report.md` 是 11 句只含数字的一行一句的陈述；
`claims.json` 有 24 条主张——每句一条对数据（`sample_n`、`csv_shape`、`csv_cell`）、一条对文本
（`text_number`），另加两条覆盖两个 CSV 的 `file_hash`；`data/samples.csv` 与 `data/differential.csv`
是交付包自己那两张表的逐格拷贝。所有 `expected` / `value` 都取自渲染 `report.html` 用的同一批变量，
没有一个是手写的。

要启用，就把 crosscheck 克隆到 OmicsFlow 会找的位置（也可以用环境变量 `CROSSCHECK_DIR`）：

```bash
git clone --depth 1 https://github.com/yuhangzhang068-afk/agent-crosscheck .cache/vendor/agent-crosscheck
.venv/bin/omicsflow demo --out deliverables/demo
```

```
[8/8] 数值核对 … 完成（耗时 0.15 秒）；24/24 VERIFIED，0 REFUTED，0 UNVERIFIABLE，0 INVALID；启发式基线 0 条发现；报告已重新渲染
```

### 它能抓到什么

`scripts/tamper_demo.sh` 把交付包复制进 `.cache/tamper_demo/`，改 `report.md` 里一个数字、改
`data/differential.csv` 里一个值，再跑一次 verify。下面是真实输出，没有改写：

```
== 工具 ==
crosscheck 0.1.0

== 1. 未改动的副本（verify 的 24 行逐条结果只留最后一行汇总） ==
24/24 VERIFIED, 0 REFUTED, 0 UNVERIFIABLE, 0 INVALID
（crosscheck verify 退出码 0）

== 2. 改动两处（各一处；改哪里由 claims.json 决定，不写死） ==
report.md（C004）："共 6 个样本" → "共 8 个样本"
data/differential.csv（C015）：gene_id=ENSMUSG00000076613 的 log2FoldChange 10.91085169648322 → 11.91085169648322

== 3. 改动后再核对（完整输出） ==
✓ C001 file_hash VERIFIED
✗ C002 file_hash REFUTED  expected='b99613c4917fa632b9006da2cd8ca734dfd00bb4d812820077f8a46a1dfe04b3' actual='8bc04e92db69c7e9b09cc42d085ba7ed05d07cb28c6cafd6b25a40ccd2d41a90'  (sha256 differs)
✓ C003 sample_n VERIFIED
? C004 text_number UNVERIFIABLE  expected=6 actual=None  (quote not found)
✓ C005 sample_n VERIFIED
✓ C006 text_number VERIFIED
✓ C007 sample_n VERIFIED
✓ C008 text_number VERIFIED
✓ C009 csv_shape VERIFIED
✓ C010 text_number VERIFIED
✓ C011 csv_shape VERIFIED
✓ C012 text_number VERIFIED
✓ C013 sample_n VERIFIED
✓ C014 text_number VERIFIED
✗ C015 csv_cell REFUTED  expected=10.91085169648322 actual=11.91085169648322  (value differs)
✓ C016 text_number VERIFIED
✓ C017 csv_cell VERIFIED
✓ C018 text_number VERIFIED
✓ C019 csv_cell VERIFIED
✓ C020 text_number VERIFIED
✓ C021 csv_cell VERIFIED
✓ C022 text_number VERIFIED
✓ C023 csv_cell VERIFIED
✓ C024 text_number VERIFIED
21/24 VERIFIED, 2 REFUTED, 1 UNVERIFIABLE, 0 INVALID
（crosscheck verify 退出码 1）

== 4. 同一份被改的包跑 heuristic-baseline（规则程序，不是 AI） ==
heuristic-baseline (rule program, not an AI)
0 finding(s)
（crosscheck heuristic-baseline 退出码 0）
```

怎么读：关于样本数的那句话已经不存在了，所以它的文本主张是 **UNVERIFIABLE**——crosscheck 不猜；
被改的 CSV 单元格不再等于主张里的值、文件也不再等于它的哈希，所以这两条是 **REFUTED**。
其余 21 条仍然成立，这正是它有用的地方：它能指出**哪一句**不再和**哪个文件**对得上。

### 它不能说明什么

- 它核对的是"报告里写的数字与数据文件一致"。它**不**证明分析方法正确，也**不**证明任何生物学结论。
- crosscheck 只在这一个流程的输出上跑过，不是被广泛验证过的工具。
- `heuristic-baseline` 是规则程序（查因果词、方向词），不查数字：上面那份被改的包它仍然是
  `0 finding(s)`。
- 包只覆盖第一个对比；六个原语用了五个（`csv_column_mean` 没用，因为报告里没有"均值"型陈述）。
- crosscheck 的两份报告是写**在包里**的，所以之后再跑 `verify`，`pack_sha256` 会和第一次不同
  （0.1 对包根下所有文件取哈希，且不校验 `manifest.json`）。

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
| [agent-crosscheck](https://github.com/yuhangzhang068-afk/agent-crosscheck) | 0.1.0（`e1e451b`） | MIT | 可选的第 8 步：核对报告里的数字与数据文件是否一致；子进程调用，从不 import，不并入 |
| [matplotlib](https://github.com/matplotlib/matplotlib) | 3.11.2 | matplotlib 许可 | PCA、样本距离、火山图、MA 图、富集条形图（色盲友好的 Okabe-Ito 配色） |
| MultiQC | 1.35 | GPL-3.0-or-later | 只作为 rnaseq 上游自带报告；我们不复制也不调用 |
| Nextflow | 26.04.9 | Apache-2.0 | 流程引擎，由 `scripts/nf` 钉版本 |

**我们自己写的部分**（包本体加报告模板，约 2,700 行）：`omicsflow` 命令行（`init` / `prepare` / `differential` /
`enrichment` / `deliver` / `report` / `demo`）、`design.yaml` 中文问答、按样本 ID 去重的输入生成器、
`0.SupFile … 6.Report` 交付映射、每级 `readme.txt`、`result_tree.html`、中文报告层，
以及 crosscheck 产物包生成器（`claims_pack.py`）和它的可选调用层（`crosscheck.py`）。
完整登记表（版本、许可证、校验值）见 [docs/THIRD_PARTY.md](docs/THIRD_PARTY.md)；为什么选它们见
[docs/research/BORROW_LIST_M1.md](docs/research/BORROW_LIST_M1.md)。

## 如何构建

本项目由 AI 编码智能体在人的主导下完成，并且报告会自己核对自己。

- **主导**：需求、架构和每一次公开发布的决定都由作者做出。写代码之前先出一页"融合架构"（借什么、补什么、
  自己写什么），经作者批准后才开工。
- **执行**：Doubao、Qoder 按写好的步骤清单工作，每步有验收命令；Claude Code 负责拆步骤和审查结果。
  每个提交的 `Co-Authored-By` 注明是哪个智能体写的。
- **先借后写**：每个功能步骤先搜索现有开源工具，候选表、许可证和选择理由见
  [`docs/research/BORROW_LOG.md`](docs/research/BORROW_LOG.md)。
- **独立验证**：每次推送前，由另一个智能体在干净克隆里重跑测试和演示，现在 CI 也会重复。报告里的数字由
  [agent-crosscheck](https://github.com/yuhangzhang068-afk/agent-crosscheck) 从数据重新计算。没有跑过的项在"已核实的事实"里标为未验证。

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
  低于 `min_size = 10`，不会进入检验；在全基因规模实测里 50 个全部进入检验
  （见 [docs/BENCHMARK_SCALE.md](docs/BENCHMARK_SCALE.md)）。
- **报告不写生物学结论。** 只陈述数字，留"请在此补充生物学解读"占位段给分析者。表格排序是几行内联
  JS，已确认自包含，但没有在浏览器里点过；打印样式没有出 PDF 核对。
- **nf-core/differentialabundance 那条路没实现**：需要 Docker 与 amd64 镜像（rnaseq 全套 28 GB，
  DA 全是 amd64）。`--engine da` 会直接拒绝并说明原因。
- **溯源配置（`workflows/config/provenance.config`）已提供但未验证**：它让 nf-prov 1.7.0 输出 BCO 与
  Workflow Run RO-Crate。Nextflow 26.04.9 能无告警解析该文件并解析出钉住的插件版本，但没有任何真实运行用过它——
  那需要 28 GB 的 rnaseq 镜像。联系人字段（agent、organization）故意留空，因为要填个人信息；
  请用不入库的本地覆盖文件提供。
- **演示数据许可未核实**（见 `docs/LICENCE_AUDIT.md` §5）：只作评估/演示，不是商业再分发素材；正式分析使用客户自有且授权的数据。
- **数值核对的范围很窄，是故意的**——见[自动核对](#自动核对用-crosscheck-核对报告自己的数字)：
  只核对报告数字与数据文件是否一致，不涉及方法与生物学；crosscheck 本身也只在这一个流程的输出上跑过。
- 早期笔记里的"20 分钟 / 单次 10 GB"没有任何测量支撑。CI（`.github/workflows/ci.yml`）在 push/PR 时跑提交门禁、黄金回归夹具、全部单测与 demo 数值核对；0.2.0 新增的商业级检查见 `docs/GOLDEN_TESTS.md`、`docs/FUZZ_TESTING.md`、`docs/PERFORMANCE_BUDGET.md`、`docs/LICENCE_AUDIT.md`、`docs/COMMERCIAL_BOUNDARY.md` 与 `docs/GATE.md` / `docs/CLIENT_DRILL.md`。
- 新环境里第一次运行约 60 秒（编译与字体缓存），之后 demo 约 3 秒。

## 仓库结构

```
omicsflow/                     包本体：cli、inputs、engine、enrichment、plots、deliver、report、demo
  datasets/demo/               4 个演示文件（56.8 KB）+ 带 sha256 的 demo_registry.json
  datasets/fetch_demo_data.py  按钉住的提交哈希下载演示文件
  templates/report.html.j2     单文件中文报告模板
  templates/report_en.html.j2  单文件英文报告模板
tests/                         单元、黄金回归、模糊测试 + 夹具（含合成 rnaseq_day1 目录树）
scripts/precommit_check.py     提交门禁：无 /Users/ 路径、无邮箱、无令牌、无 >2 MB 文件
scripts/make_golden.py         重新生成合成黄金夹具
scripts/tamper_demo.sh         篡改演示：报告与数据对不上时 crosscheck 能抓到什么
scripts/nf、scripts/summarise_run.py、workflows/   第 1 天的上游运行器与配置
docs/ARCHITECTURE_DRAFT.md     架构草图与 §7 变更（PyDESeq2 默认、DA 可选）
docs/BENCHMARK_DAY1.md         第 1 天实测数字，含没能测到的项
docs/DATASETS.md               测试数据：来源、许可证、校验值
docs/THIRD_PARTY.md            每个借用件的版本与许可证
docs/LICENCE_AUDIT.md          商业使用/再分发许可矩阵
docs/COMMERCIAL_BOUNDARY.md    归属、开源核心与收费服务边界、风险提示
docs/DISCLAIMER.md             报告免责声明与已验证范围
docs/STATISTICAL_REVIEW.md     独立统计审查材料（≤1 万字，仅合成设计）
docs/PERFORMANCE_BUDGET.md     实测耗时、内存预算与未测项
docs/GOLDEN_TESTS.md           各分析黄金回归夹具
docs/FUZZ_TESTING.md           坏输入与变异模糊测试
docs/OFFLINE_CHECK.md          断网拦截 demo 验证
docs/templates/                合同/交付模板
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
