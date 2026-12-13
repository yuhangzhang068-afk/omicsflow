# 融合架构草图（M1 前置）

日期：2026-12-13。状态：**草图，未实现**。本轮没有写任何代码、没有拉镜像、没有装软件、没有碰 Docker。
依据是 `docs/research/DOWNSTREAM_SURVEY.md`（M0.5）与 `docs/BENCHMARK_DAY1.md`（Day 1 实测）。

## 0. 一句话结论

上游借 `nf-core/rnaseq`、下游借 `nf-core/differentialabundance`、溯源借 `nf-prov` 插件；
**我们自己只写"胶水 + 交付目录 + 中文层"**，估计 1,600–2,400 行（其中约一半是模板与配置）。
最大的不确定性不是算法，是 **amd64 镜像** 与 **磁盘**。

## 1. 分层与数据流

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

  subgraph L2["下游（借用）nf-core/differentialabundance 2.0.0"]
    DA["DESeq2 差异<br/>+ 本地 GSEA"]
  end

  subgraph L3["溯源（借用）"]
    PROV["nf-prov 1.7.x 插件<br/>BCO + Workflow Run RO-Crate"]
    PR["nf-core/provenancereport 1.0.1<br/>（M3 再评估）"]
  end

  subgraph L4["我们自己的代码"]
    CLI["一键命令 omicsflow"]
    MAP["交付目录映射<br/>0.SupFile … 6.Report"]
    RD["每级 readme.txt"]
    TREE["result_tree.html"]
    ZH["中文报告层"]
    STD["结果标准化接口<br/>计数矩阵 / 样本信息表 / 差异结果表"]
  end

  CLI --> RN
  CLI --> DA
  SS --> RN
  O --> DA
  CT --> DA
  RN -->|"salmon.merged.gene_counts_length_scaled.tsv"| DA
  RN --> MAP
  DA --> MAP
  RN --> STD
  DA --> STD
  PROV -.->|"配置挂载，不改流程脚本"| RN
  PROV -.-> DA
  MAP --> RD
  RD --> TREE
  MAP --> ZH
```

## 2. 各层用什么现成件

| 层 | 借用件 | 版本与许可证 | 我们的角色 |
|---|---|---|---|
| 上游 | `nf-core/rnaseq` | 3.28.0，MIT，**已实测跑通** | 只提供 wrapper（`scripts/nf`、`workflows/run_nfcore.sh`）与资源上限配置 |
| 下游 | `nf-core/differentialabundance` | 2.0.0，MIT，**未运行过** | 生成它的三个输入文件；不做差异分析本身 |
| 溯源 | `nf-prov` 插件 | 1.7.x（见 §5.3），Apache-2.0 | 只加配置块；README 明确"不需要改流程脚本" |
| 溯源（备选） | `nf-core/provenancereport` | 1.0.1，MIT | **M3 再评估**：它要自己的 Quarto 镜像，且我们本来就要写中文笔记本，是否用它来渲染留到 M3 决定 |
| QC 汇总 | MultiQC | 1.35，GPL-3.0-or-later | rnaseq 自带一份；中文层可用它的 custom content 机制扩展 |
| 报告 | Quarto（容器内） | DA 镜像里钉 1.7.31，MIT | 中文层见 §5.4 的待决项 |
| 编排 | `nf-core/tools` 的范式 | 4.2.2，MIT | 只借鉴"生成 params 文件后 exec `nextflow run`"，不引入依赖 |

## 3. 连接点：哪个文件、哪个参数

| 从 | 到 | 传递的东西 | 精确位置 |
|---|---|---|---|
| `design.yaml` + `samplesheet.csv` | DA | 样本信息表 | `--input observations.tsv`；`--observations_id_col` 用 rnaseq 的样本 ID（矩阵列名） |
| `design.yaml` | DA | 对比定义 | `--contrasts contrasts.yaml`，YAML 写法：`id` + `comparison: [variable, reference, target]` + 可选 `blocking_factors` |
| rnaseq | DA | 计数矩阵 | `--matrix salmon/salmon.merged.gene_counts_length_scaled.tsv`；`--features_id_col gene_id`、`--features_name_col gene_name`（列名已在本机输出里核实） |
| rnaseq | DA | 基因长度 | 用 length_scaled 矩阵时**不需要** `--feature_length_matrix`；若改用原始 counts，则必须同时给 `salmon.merged.gene_lengths.tsv` |
| rnaseq | DA | 注释 | `--gtf`，仅用于 `tables/annotation1`；不给也能跑（基因名来自矩阵的 `gene_name` 列） |
| DA | 交付目录 | 差异结果 | `tables/differential/*` → `4.Differential/`；`plots/differential/*` → `4.Differential/` |
| DA | 交付目录 | 富集结果 | `tables/gsea/*`、`plots/gsea/*` → `5.Enrichment/` |
| DA | 交付目录 | 英文报告 | `report/<study_name>.html` → `6.Report/` |
| rnaseq | 交付目录 | 定量 | `salmon/*` → `3.Quant/`；`star/` 或 `hisat2/` + BAM 统计 → `2.Mapping/` |
| rnaseq | 交付目录 | 质控 | `fastqc/`、`multiqc/` → `1.QC/`；`salmon/deseq2_qc/`（PCA、样本距离）可并入 `4.Differential/` 作探索性图表 |
| 全部 | 交付目录 | 溯源 | `pipeline_info/`、输入校验值、`software_versions.yml`、BCO / RO-Crate → `0.SupFile/` |

两个容易踩的细节：

- rnaseq 的 samplesheet **一个样本可能占多行**（Day 1 的 `WT_REP1` 就有两行不同 fastq 对），
  而合并后的 salmon 矩阵是每样本一列。生成 `observations.tsv` 时必须按样本 ID 去重。
- DA 的实际输出路径里多一层 `${meta.paramset_name}`，官方文档没写，映射代码要按实际路径取。

## 4. 我们自己写的部分（规模为估算，未实现）

| 组件 | 做什么 | 估算规模 |
|---|---|---|
| 一键命令 `omicsflow` | `run` / `deliver` / `report` 三个子命令；生成 params 文件后 exec `nextflow run`，不重新实现编排 | 250–350 行 |
| `design.yaml` 问答 | 中文选择题 → 实验设计声明（分组列、水平、对比、批次） | 200–300 行 |
| 输入生成器 | `design.yaml` + samplesheet → `observations.tsv` + `contrasts.yaml`（含按样本 ID 去重） | 120–180 行 |
| 交付目录映射 | rnaseq 与 DA 的输出 → `0.SupFile` … `6.Report` 编号目录 | 300–450 行 |
| 每级 `readme.txt` | 每个目录一份说明（内容、来源流程、生成参数、文件清单） | 100–150 行 |
| `result_tree.html` | 交付包目录树页面 | 120–180 行 |
| 结果标准化接口 | 固定计数矩阵 / 样本信息表 / 差异结果表的列名与格式，给多组学整合留入口 | 150–250 行 |
| 中文报告层 | 中文模板、术语表、`_language.yml`（若用 Quarto）或 `*_mqc.*` 自定义内容（若用 MultiQC） | 400–600 行，多为模板 |
| **合计** | | **约 1,600–2,400 行**，其中约一半是模板与配置 |

## 5. 已知风险与未验证假设

### 5.1 amd64 问题：两条路并排

DA 2.0.0 的**每一个 pinned 镜像标签都只有 amd64**，本机是 arm64。两条路：

| 维度 | 路 A：Wave 现场构建 arm64 | 路 B：Rosetta 模拟 amd64 |
|---|---|---|
| 做法 | `-profile docker,arm64`：`wave.enabled=true`、`wave.freeze=true`、`wave.strategy='conda,container'`，运行期让 Seqera Wave 按 conda 配方构建 aarch64 镜像 | `-profile docker,emulate_amd64`：`docker.runOptions` 加 `--platform=linux/amd64`，直接用上游 pinned 的 amd64 镜像 |
| 镜像来源 | Wave 构建产物（含完整 conda 环境） | 上游 `community.wave.seqera.io` 的 pinned 标签 |
| 磁盘（压缩层） | 构建产物未实测；按经验**比路 B 更大**（conda 环境不精简） | 最小集（不含报告）约 1.2–1.6 GB；含报告约 2.3 GB；全功能约 8.6 GB |
| 磁盘（落盘） | **未实测** | **未实测**。按压缩层的 1.5–3 倍保守估（经验，未验证）：最小集 1.8–4.8 GB，含报告 3.5–6.9 GB，全功能 12.9–25.8 GB |
| 联网 | 运行期必须访问 Seqera Wave 服务；构建期还要拉 conda 包 | 只在拉镜像时联网 |
| 预计耗时：拉取 | 不适用（不拉上游镜像） | 按 run3 实测速率外推（见下方"外推依据"）：最小集 **约 2–4 分钟**，含报告 **约 3–6 分钟**，全功能 **约 12–23 分钟**。**外推，未验证** |
| 预计耗时：构建 | **未实测**。Wave 要解析 conda 配方并构建，按每个镜像数分钟到数十分钟估（经验，未验证）；最小集涉及 7–10 个镜像，**估 30–90 分钟**；`wave.freeze=true` 之后可复用 | 不适用 |
| 预计耗时：运行 | 与路 B 同一套流程，但跑的是自建 arm64 镜像，速度应接近原生（**未验证**） | Rosetta 比原生慢，倍数**本机无证据**。工作量可估：rnaseq 自带的 DESeq2 QC 在同一数据上实测只要 7 s / 35 s（arm64 原生），DA 的差异分析是同一量级，慢 2–5 倍（经验，未验证）仍是分钟级。**真正的耗时风险是 Quarto 报告渲染**（1008 MB 镜像，Java + pandoc + R），Rosetta 下未验证 |
| 失败面 | 配方缺 aarch64 包就构建失败：`dream`（variancepartition 无 aarch64 构建）、`propd` / `grea`（propr 不在 Bioconda）大概率构建不出来；`deseq2` / `limma` 有 aarch64 配方，机会最大 | 上游发布时测的就是 amd64，失败面最小；风险是 Rosetta 下 R / Bioconductor / Java 栈行为异常 |
| 可复现性 | 依赖 Wave 服务与 conda 频道当时的状态；`wave.freeze` 能冻结，但要额外记录 | 直接用上游 pinned 标签，最可复现 |
| 本机证据 | **无** | **有，但很弱**：Day 1 的 29 个镜像里有 3 个 amd64 走 Rosetta 跑完 234 个任务，可它们只是 pigz（16.7 MB）、seqtk（21.6 MB）、barrnap（320 MB）三个小命令行工具。**把 672 MB 的 DESeq2 镜像或 1008 MB 的 Quarto 镜像整体放到 Rosetta 下跑，本机没有任何证据。** |

**外推依据（路 B 的拉取耗时）**：Day 1 的 `run3` 与 `warm` 两次运行的输入与任务数完全相同（234 tasks / 0 failed），
唯一差别是 run3 多拉了一个镜像 `community.wave.seqera.io/library/multiqc:1.35--6af295f01b9d77f1`（arm64，落盘 2.13 GB）。
墙钟 714 s 对 599 s，差 115 s，即**约 18.5 MB/s 的落盘等效速率**（含下载与解压，且与 234 个任务并行）。
这是本机唯一一条可用来外推的拉取证据，局限有三：单点；压缩下载量未知（因此推不出真实网络速率）；
拉取与运行重叠，115 s 是上界。DA 的镜像同样在 `community.wave.seqera.io`，与该镜像同源。

**推荐：先走路 B，并且第一轮只跑"DESeq2 + 本地 GSEA + 关闭报告模块"。** 理由：

1. 失败面最小、最可复现，不需要运行期联网；
2. 本机至少有"amd64 镜像能在 Rosetta 下跑完"这一条证据（尽管只覆盖小工具）；
3. 把风险最高的 Quarto 镜像（1008 MB，含 Java + pandoc）从第一轮里摘出去，用 `--disable_report_modules` 先把差异与富集跑通，报告作为第二轮单独处理；
4. 功能集主动收窄：不用 `dream` / `propd` / `grea`（两条路都难），不用 `gprofiler2`（运行期必须联网 `biit.cs.ut.ee`）。

路 A 留作后续优化：等外置盘到货、且路 B 的耗时被证明不可接受时再评估。
第三条路（`-profile conda` 直接用 Bioconda 的 aarch64 包）**未评估**，初步判断会卡在 Quarto 进程——
它来自容器镜像而不是 conda 配方。

### 5.2 磁盘

- 现状（2026-12-13 只读盘点）：colima profile `omicsflow` 里 **0 个镜像**；宿主机数据卷空闲 **50 GiB**；虚拟机磁盘 **40 GiB**。
- 拉 DA 全功能若落盘 12.9–25.8 GB（未验证），宿主机空闲会掉到 **24–37 GiB**，**可能跌破 30 GiB 告警线**；
  含报告集落盘 3.5–6.9 GB（未验证）则仍在 43–46 GiB；最小集 1.8–4.8 GB（未验证）仍在 45–48 GiB，安全。
- 关键约束：**rnaseq 全套落盘 28.35 GB（实测）**，加上 DA 全功能会超出 40 GiB 的虚拟机磁盘。
  "一次只保留一条流程的镜像"这条规则在这里是硬约束，不是习惯。
- 外置盘未到货前，rnaseq 不重拉（作者已定）。

### 5.3 nf-prov 版本限制

- `nf-prov` 1.8.x 要求 Nextflow ≥26.10；1.7.x 要求 ≥25.10（README 的 Requirements 表，已核实）。
- 我们钉的是 **Nextflow 26.04.9**，所以**只能用 nf-prov 1.7.x**。
- 升级 Nextflow 的代价：rnaseq 3.28.0 在 26.04.9 上已实测跑通，升版本要重测，
  而重测需要 28 GB 镜像——外置盘到货前做不了。**结论：现在锁死 1.7.x。**

### 5.4 其它未验证假设

1. DA 从未在本机运行过：版本检查、耗时、内存峰值、输出路径全未实测。
2. DA 的 `process_low` 档位要 12 GB，本机虚拟机只有 8 GiB，需要像 rnaseq 那样再压一档；压到多少未验证。
3. DA 2.0.0 的报告进程叫 `QUARTONOTEBOOK`，而 nf-core modules 里的 `quartonotebook` 已于 2026-08-19 弃用；
  DA 实际引用哪个版本、后续是否迁移到 `quarto/notebook`，未核实。
4. DA 不提供 edgeR；要 edgeR 只能单独调 nf-core `edger/differential` 模块。是否需要，待作者定。
5. 候选演示数据集（DA `test_full` 的小鼠矩阵）**数据本身的许可证核实不到**（无 accession、无逐数据集许可证），只有仓库 MIT。
6. 交付目录没有现成方案（调研结论），所以 §4 的规模估算没有可参照的先例，误差可能很大。
7. **本轮没有做 dry-run / `nextflow config`**，所以"到底要拉哪几个镜像"仍是按镜像清单加总推出来的，不是流程解析出来的。
   要给出准确清单，需要一次不拉镜像的解析（`nextflow config nf-core/differentialabundance -profile docker,...`）；
   它会下载流程源码与 nf-schema 插件到 `.nextflow/`，本轮按"不装软件"的限制没有做。

## 6. 需要作者决定的事项

1. **amd64 走哪条路**（推荐路 B + 第一轮关报告模块）。
2. **第一轮拉哪个集合**：最小集（不含报告，约 1.2–1.6 GB 压缩）还是含报告（约 2.3 GB 压缩）。推荐最小集。
3. **是否批准做一次不拉镜像的流程解析**，以拿到准确的镜像清单与大小（会下载流程源码与插件到 `.nextflow/`）。
4. **中文报告层的渲染位置**：宿主装 Quarto（作者已暂缓）／复用 DA 的 Quarto 容器镜像（同样有 amd64 问题）／
   用纯 Python 生成静态 HTML（无新依赖、无镜像，代价是放弃 Quarto 排版）。推荐先做第三种，Quarto 留作可选增强。
5. **是否需要 edgeR**。
6. **演示数据集选哪个**（M0.5 §3 的三个候选，候选 1 的数据许可证核实不到）。

## 7. 变更（2026-12-13，Claude Code 批准，HANDOFF_DOUBAO §1）

- 原草案把 `nf-core/differentialabundance`（经 Rosetta）当作唯一下游；现改为
  **默认 PyDESeq2（主机 Python 虚拟环境，无需 Docker）+ DA 作为可选引擎**。
- 理由：该路线要拉 amd64 镜像、本机无运行证据、受磁盘与内存限制；作者要求一两天内能展示。
- 两个引擎输出同一套标准列（`gene_id, gene_name, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj`），
  交付层与报告层不关心引擎——这正是草案 §4 的"结果标准化接口"。
- 富集改用 `gseapy` 的本地 GMT prerank（离线）；报告层改用 Jinja2 生成单文件静态 HTML
  （对应 §6 第 4 项的第三种方案；Quarto 留作可选增强）。
- DA 路线排在门 G2 之后，作为后续增强，不阻塞交付。
- 本变更不改变上游（nf-core/rnaseq 3.28.0）与溯源（nf-prov 1.7.x）两层。
