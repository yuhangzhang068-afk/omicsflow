# 下游借鉴调研（M0.5）

日期：2026-12-13。范围：在写任何自己的下游 R 脚本之前，先看清能借什么。

方法：只读公开页面与仓库（GitHub API、jsDelivr、Bioconductor、PyPI、Anaconda API、nf-co.re、
Quarto 文档、MultiQC 文档）。**没有拉任何镜像、没有安装任何软件、没有运行任何容器**；
除本文档外没有改动任何文件。

## 0. 结论先行

| 模块 | 借什么 | 补什么 | 自己做什么 |
|---|---|---|---|
| 差异分析 | `nf-core/differentialabundance` 2.0.0，或直接调它的 nf-core modules / subworkflows | arm64 镜像方案（§1.6）；edgeR（DA 不提供）；rnaseq → DA 的矩阵适配 | 编排、交付目录映射、结果表标准化 |
| 富集 | DA 的 `gsea`（本地 GMT）；nf-core `gsea/gsea` module；`gseapy` 作 arm64 原生备选 | 离线 GMT 打包；`gprofiler2` 必须联网，要决定是否禁用 | 交付目录、富集结果表标准化 |
| 报告 | DA 在容器内用 Quarto 生成的 HTML 报告；Quarto `lang: zh`；MultiQC 1.35 的 custom content | 中文报告层（M3 再定） | 中文模板与术语表 |
| 可复现记录 | `nf-core/provenancereport` 1.0.1 + `nf-prov` 插件 | 版本门槛：我们钉 Nextflow 26.04.9，只能用 nf-prov 1.7.x（1.8.x 要 ≥26.10） | 交付包 readme、目录树页 |
| 一键命令 | `nf-core/tools` 的范式：生成 params 文件后 exec `nextflow run` | — | `omicsflow` 命令本身、`design.yaml` |
| 交付目录 | **没有现成的**（§2.7） | — | 编号目录、每目录 readme、`result_tree.html` 全部自己写 |

一句话判断：下游的"分析"和"溯源"两半都有成熟件可借，自己要写的只有交付目录和中文层；
真正的风险不在算法，而在 **arm64 镜像** 和 **磁盘**。

## 1. nf-core/differentialabundance 2.0.0

### 1.1 基本事实（实查）

| 项 | 值 |
|---|---|
| 最新 release | 2.0.0；GitHub release 发布 2026-06-23，CHANGELOG 写 `## v2.0.0 - 2026-05-26`；dev 分支已在 2.0.0 之后 |
| 许可证 | MIT |
| 活跃度 | 最近推送 2026-11-27；98 star；109 open issue |
| Nextflow 要求 | `nextflowVersion = '!>=25.10.4'`（与 rnaseq 3.28.0 同一个字符串；我们钉的 26.04.9 已实测跑通 rnaseq，故门槛满足。**DA 自己的版本检查未实测**） |
| 插件 | `nf-schema@2.5.1` |
| 参数 | 189 个 schema 参数 |
| DOI | 10.5281/zenodo.7568000 |

### 1.2 输入契约（与最初设想不同）

没有 `--design` / `--abundance` 这类参数。真实输入是：

- `--input`：observations（样本信息表），含样本列与分组列
- `--matrix`：一个合并好的矩阵
- `--contrasts`：一个文件，**格式按扩展名推断**，两种写法字段名不同（已对照 `docs/usage.md` 原文核实）：
  - CSV/TSV：列依次为 `id`、`variable`、`reference`、`target`，可选 `blocking`（分号分隔多列）、
    `exclude_samples_col`、`exclude_samples_values`
  - YAML：`contrasts:` 列表，每项 `id` + `comparison: [variable, reference, target]`，
    可选 `blocking_factors: [...]`、`exclude_samples_col`、`exclude_samples_values`；
    也可以改用 `formula: "~ condition + replicate"` + `make_contrasts_str: "conditiontreated"`，
    两种写法可在同一个 YAML 里混用
  - `reference` 是基线水平：target 相对 reference 高表达则 fold change 为正
- `--feature_length_matrix`、`--gtf`、`--gene_sets_files`、`--study_type`（默认 rnaseq）
- 必填：`study_name`、`study_type`、`input`、`outdir`，以及 `observations_id_col` / `features_id_col` / `features_name_col`
- 多参数组用 `--paramsheet`；优先级 paramsheet > CLI > 默认值

### 1.3 从 rnaseq 交接该给哪个矩阵（本机已核实文件存在）

DA 文档不建议只给原始 `salmon.merged.gene_counts.tsv`，应给 `gene_counts_length_scaled.tsv`
或 `gene_counts_scaled.tsv`，或者原始 counts **加** `salmon.merged.gene_lengths.tsv`。

本机 `.omicsflow/spike_day1/runs/rnaseq_arm64_warm_local/pipeline_out/salmon/` 里这四个文件都在：
`gene_counts.tsv`、`gene_counts_length_scaled.tsv`、`gene_counts_scaled.tsv`、`gene_lengths.tsv`，
各 126 行（含表头，即 125 个基因）、5 个样本列。

### 1.4 方法与富集

- `differential_method`：`deseq2`（默认）| `limma` | `dream` | `propd`。**没有 edgeR**；limma-voom 走 `rnaseq_limma` profile。
- DESeq2 默认 `deseq2_shrink_lfc_type='ashr'`、`deseq2_alpha=0.1`。
- `functional_method`：`none`（默认）| `gsea` | `gprofiler2` | `decoupler` | `grea`。
  - `gsea` 本地跑，只需本地 GMT。
  - **`gprofiler2` 有硬联网依赖**：nf-core 模块模板里 `base_url <- paste0("https://biit.cs.ut.ee/", opt$archive)`，
    还要 `set_base_url()`、`get_version_info()`，没有离线模式。
  - `grea` 需要 `--propd_save_adjacency`。
- **DA 不产出 MultiQC**（`skip_features: [fastqc, multiqc]`）。

### 1.5 输出

- `report/`：HTML（文件名由 `study_name` 决定）+ `.zip` Quarto bundle + `gsea/*.png`
- `plots/`：qc、exploratory、differential volcano、gprofiler2、decoupler、proteus
- `tables/`：annotation1、processed_abundance、differential、gsea、gprofiler2、decoupler
- `shinyngs_app/`
- `pipeline_info/`：execution_report / timeline / trace / dag、pipeline_report、software_versions.yml、params.json、samplesheet.valid.csv

注意：实际路径里多一层 `${meta.paramset_name}`，官方文档没有写。

### 1.6 镜像与 arm64（本节是最大风险）

- 全部镜像在 `community.wave.seqera.io`；**每一个 pinned tag 都只有 amd64**。
- 仓库自带的 arm64 profile（已抽查 `nextflow.config` 原文）：`process.arch='arm64'`，注释写
  "For now if you're using arm64 you have to use wave for the sake of the maintainers"，
  配 `wave.enabled=true`、`wave.freeze=true`、`wave.strategy='conda,container'`
  （另设 `apptainer.ociAutoPull` / `singularity.ociAutoPull`，与 docker 无关）。
  另一条路是 `emulate_amd64`：`docker.runOptions = '-u $(id -u):$(id -g) --platform=linux/amd64'`。
- arm64 profile 的含义是**运行期让 Seqera Wave 现场按 conda 配方构建镜像**，因此：
  运行期要联网访问 Wave 服务；`wave.freeze=true` 表示构建结果会被冻结复用。
  结合 §2.3 的平台矩阵可以推断（**推断，未验证**）：`dream`（依赖 variancepartition，无 aarch64 构建）
  与 `propd` / `grea`（依赖 propr，不在 Bioconda）在 arm64 上大概率构建不出来；
  `deseq2` 与 `limma` 两条路有 aarch64 配方，机会最大。
- `conf/containers_docker_arm64.config` 存在，但 **nextflow.config 没有 include 它**（休眠）。
- 使用文档里完全没提 arm64 / Apple Silicon。历史 issue #217（v1.4.0，M1 上 pandoc 转换失败）已关闭。
- 压缩层大小（**磁盘落盘大小未实测**）：

  | 镜像 | 压缩层合计 |
  |---|---|
  | Quarto（jupyter_matplotlib_papermill_quarto_r-rmarkdown） | 1008.0 MB |
  | r-shinyngs | 709.5 MB（amd64；存在 arm64 tag 但未被引用） |
  | affy | 686.2 MB |
  | DESeq2 | 672.0 MB |
  | proteus | 659.6 MB |
  | decoupler | 630.4 MB |
  | atlas | 619.9 MB |
  | variancepartition | 593.1 MB |
  | propd | 513.0 MB |
  | gprofiler2 | 501.5 MB |
  | limma | 404.7 MB |
  | grea | 401.5 MB |
  | r-base | 398.4 MB |
  | gsea | 396.1 MB |
  | pandas_python | 202.4 MB |
  | coreutils | 58.7 MB |
  | csvtk | 52.0 MB |
  | p7zip | 51.5 MB |
  | gawk | 43.4 MB |
  | **合计** | **约 8.6 GB** |

- 没有 arm64 镜像的：DESeq2、limma、gprofiler2、Quarto、decoupler、variancepartition、propr、proteus、geoquery、pandas_python、coreutils。

### 1.7 资源与测试

- base.config：`process_single` 1 cpu / 6 GB，`process_low` 2 cpu / 12 GB（QUARTONOTEBOOK 属 process_low），
  `process_medium` 6 cpu / 36 GB。文档建议 `NXF_OPTS='-Xms1g -Xmx4g'`。
  样本上百时建议关掉 `PLOT_EXPLORATORY|PLOT_DIFFERENTIAL|QUARTONOTEBOOK|MAKE_REPORT_BUNDLE|SHINYNGS_APP`。
- **本机 8 GiB 虚拟机跑不动 `process_low` 的 12 GB 档位**，需要像 rnaseq 那样再压一档
  （`workflows/config/laptop_resources.config` 已有先例）。
- `test` profile：小鼠 SRP254919，top-1000 覆盖基因，6 样本 3v3，长度是伪造的，
  需要 27.8 MB Ensembl GRCm38.81 GTF + 小鼠 Hallmark GMT。
- `test_full`：用 `rnaseq_featurecounts_merged_gene_counts.tsv`（4,724,309 B），
  `paramset_name = "deseq2_rnaseq_gsea,deseq2_rnaseq_gprofiler2"`，`gprofiler2_organism='mmusculus'`，`seed=10`。
- 报告由容器内 Quarto 渲染（镜像 tag `6d15193ce3dfc665`，环境里钉 quarto 1.7.31、papermill 2.6.0），
  笔记本 `assets/differentialabundance_report.qmd`（1457 行，含 Abstract / Data / Results / Methods / Appendices，
  自动生成方法描述、参数表、软件版本与引用），可用 `--disable_report_modules`。
  **宿主机不需要装 Quarto。**

## 2. 其他可借组件

### 2.1 `nf-core/provenancereport` 1.0.1 + `nf-prov`（本次调研最大的发现）

原计划手写的 `run_manifest.json` + `software_versions.txt` + 输入校验值，这一套已经有人做了：

- `nf-core/provenancereport` 1.0.1：MIT，release 2026-11-10，仓库 2026-06-11 创建、2026-11-11 推送，2 star，未归档。
  自述："Generate reproducible Quarto reports together with an audit trail of inputs, checksums, software versions,
  runtime environments, and provenance metadata."
- 输出（`docs/output.md` @1.0.1）：
  - `md5sum/provenancereport.md5`：samplesheet 输入、原始笔记本、报告、可选评审文档的校验值
  - `multiqc/multiqc_report.html`：输入、输出、校验值、参数、软件、运行环境的可读汇总
  - `pipeline_info/manifest_<timestamp>.bco.json`：BioCompute Object
  - `ro-crate-metadata.json`：Workflow Run RO-Crate
  - `params_<timestamp>.json`
- 底层是 `nextflow-io/nf-prov` 插件（Apache-2.0，2026-12-10 推送），README 明确
  "You do not need to modify your pipeline script in order to use the `nf-prov` plugin."
  支持 `bco`、`dag`、`wrroc`、`gexf`，1.8.0 新增 `prov.directory`。
- **版本门槛（实查 README 的 Requirements 表）**：1.8.x 要 Nextflow ≥26.10，1.7.x 要 ≥25.10。
  我们钉的是 26.04.9，所以**只能用 nf-prov 1.7.x**，或者把 Nextflow 升上去（要作者决定）。
- 局限：BCO / RO-Crate 是机器可读格式，不是编号交付目录。

### 2.2 可直接调用的 nf-core modules / subworkflows

仓库 `nf-core/modules`（MIT，默认分支 2026-12-12 推送，972 个 module 目录）：

| 模块 | 容器 | 许可证 | 备注 |
|---|---|---|---|
| `deseq2/differential` | `community.wave.seqera.io/library/bioconductor-deseq2_bioconductor-limma_bioconductor-apeglm:7fccb58b6c45d084` | — | 输出 `*.deseq2.results.tsv`、`*.dds.rld.rds`、`*.normalised_counts.tsv`、`*.rlog.tsv`、`*.vst.tsv`、`*.R_sessionInfo.log`、`versions.yml` |
| `limma/differential` | 同族 | — | 被 `abundance_differential_filter` 使用 |
| `edger/differential` | `community.wave.seqera.io/library/bioconductor-edger_bioconductor-limma:9157ebf19fbdc614` | GPL >=2 | **DA 不提供 edgeR，要用只能单独调这个模块**；`ext.args` 含 `filter_by_expr`（默认 FALSE）、`norm_method`（TMM）、`test_method`（`qlf`\|`lrt`）、`robust`（TRUE，与 edgeR 自身默认 FALSE 不同）、`prior_count`（2）、`adjust_method`（BH） |
| `gsea/gsea` | `community.wave.seqera.io/library/gsea:4.3.2--a7421d7504fd7c81` | BSD-3-clause | 跑 `gsea-cli GSEA -res … -cls "${cls}#${target}_versus_${reference}" -gmx "$gmx"` |
| `gprofiler2/gost` | `community.wave.seqera.io/library/r-ggplot2_r-gprofiler2:fab855ea9f680400` | MIT（QBiC） | **运行期必须联网** |
| `decoupler/decoupler` | — | GPL v3 | |
| `quarto/notebook` | — | quarto MIT、papermill BSD-3 | **`quartonotebook` 的替代品** |
| `quartonotebook` | — | `deprecated: true`，`deprecation_date: "2026-08-19"` | 不要用 |
| `multiqc` | — | GPL-3.0-or-later | |

子工作流：

- `abundance_differential_filter`：含 `LIMMA_DIFFERENTIAL`、`DESEQ2_DIFFERENTIAL`、`PROPR_PROPD`、
  `CUSTOM_FILTERDIFFERENTIALTABLE`、`VARIANCEPARTITION_DREAM`；`getDifferentialMethodParams` 给出各方法的
  logFC / padj 列名（deseq2→`log2FoldChange`/`padj`，limma→`logFC`/`adj.P.Val`，propd→`LFC`/`significant`，dream→`logFC`）。
- `differential_functional_enrichment`：含 `GPROFILER2_GOST`、`CUSTOM_TABULARTOGSEAGCT/CLS/CHIP`、`GSEA_GSEA`、
  `PROPR_GREA`、`DECOUPLER_DECOUPLER`。**如果 DA 的整体形状不合用，可以只调这个富集子工作流。**

风险：DA 2.0.0 的报告进程叫 `QUARTONOTEBOOK`，而 nf-core modules 里的 `quartonotebook` 已于 2026-08-19 弃用。
DA 2.0.0 实际引用的是哪个版本、后续是否会迁移，**未核实**。

### 2.3 arm64 平台矩阵（Bioconda / conda-forge，Anaconda API 实查）

| 包 | 许可证 | 最新版 | 平台 |
|---|---|---|---|
| `bioconductor-deseq2` | LGPL (>=3) | 1.50.2 | linux-64、linux-aarch64、osx-64、**osx-arm64** |
| `bioconductor-limma` | GPL (>=2) | 3.68.5 | linux-64、linux-aarch64、osx-64、**osx-arm64** |
| `bioconductor-edger` | GPL (>=2) | 4.10.7 | linux-64、linux-aarch64、osx-64、**osx-arm64** |
| `gseapy` | BSD-3-Clause | 1.3.2 | linux-64、linux-aarch64、noarch、osx-64、**osx-arm64**；PyPI 有 `macosx_11_0_arm64` 与 `manylinux2014_aarch64` wheel |
| `gsea` | BSD-3-Clause | 4.3.2 | noarch |
| `decoupler` | GPL-3.0 | 1.5.0 | noarch |
| `multiqc` | GPL-3.0-or-later | 1.35 | linux-64、noarch、osx-64（无 osx-arm64） |
| `nf-core` | MIT | 4.2.2 | noarch |
| `bioconductor-variancepartition` | GPL-2 | 1.40.2 | linux-64、noarch、osx-64（**无 aarch64 / osx-arm64**） |
| `bioconductor-propr` | — | — | **bioconda 与 conda-forge 都返回 404** |

结论：DESeq2 / limma / edgeR / gseapy 在 Apple Silicon 上是安全的；
DA 的 `dream` 依赖 variancepartition（无 arm64 构建），`propd` / `grea` 依赖 propr（根本不在 Bioconda）。
`gseapy` 是 GSEA CLI 的 arm64 原生、可离线替代。

### 2.4 MultiQC 1.35（报告层的一半可以白拿）

- PyPI：1.35，2026-05-13 上传，`multiqc-1.35-py3-none-any.whl`，GPL-3.0-or-later。
  **纯 Python wheel，pip 在 Apple Silicon 上能装**（尽管 Bioconda 没有 osx-arm64 构建）。
- Custom Content：文件名以 `*_mqc.(yaml|yml|json|txt|csv|tsv|log|out|png|jpg|jpeg|html)` 结尾即可被自动发现；
  `custom_data:`、`plot_type` ∈ `generalstats|table|bargraph|linegraph|boxplot|scatter|heatmap|violin`、
  `parent_id` / `parent_name` / `parent_description` 分组、`custom_content.order`；一个 section 只能一张图。
- 定制项（与中文层、版本文件直接相关）：`software_versions:` 或独立的 `*_mqc_versions.(yml|yaml)`
  （多个文件会合并）、`disable_version_detection`、`skip_versions_section`、`report_header_info`
  （Contact E-mail / Application Type / Project Type / Sequencing Platform / Sequencing Setup）、
  `title`、`subtitle`、`intro_text`、`report_comment`、`custom_logo`、`section_comments`（Markdown）、
  `module_order`、`top_modules`、`report_section_order`、`custom_plot_config`、`custom_table_header_config`、
  `table_columns_name`、`sample_names_replace`、`--sample-names`、`show_analysis_paths: False`、`show_analysis_time: False`。
- 即：交付报告里"服务方风格"的那部分，多数是 YAML 配置而不是代码。

### 2.5 Quarto 与中文

- Quarto CLI v1.12.3（2026-11-17），release 资产含 `quarto-1.12.3-linux-arm64.deb/.tar.gz`、`quarto-1.12.3-macos.pkg/.tar.gz`。
  许可证文件是 `COPYING.md`（MIT，Posit Software），GitHub 的 license 字段报 `NOASSERTION`。
- 语言：官方文档写明 "Chinese (`zh`; Traditional: `zh-TW`)" 已有完整翻译；设 `lang: zh` 后可在 `language:` 下覆盖
  `crossref-fig-title`、`crossref-tbl-title`、`crossref-eq-prefix`，也支持自定义 `_language.yml`，
  `$quarto.language.*$` 暴露给 Pandoc 模板。**中文报告层主要是配置工作，不是本地化工程。**
- 官方中文参考：Bioconductor `RNAseq123` 自带中文 vignette
  `limmaWorkflow_CHN.html`（标题"使用limma、Glimma和edgeR，RNA-seq数据分析易如反掌"，
  8711 个中日韩字符，配套 `limmaWorkflow_CHN.R`，包许可证 Artistic-2.0）。
  可以当中文报告的术语表与结构参考。

### 2.6 R 侧依赖（只查版本与许可证，未安装）

`renv` 1.3.1（MIT）、`rmarkdown` 2.32（MIT）、`knitr` 1.52（GPL-2|GPL-3）、`officer` 0.7.9（MIT）。
renv 文档提醒：它会自动 bootstrap 并询问是否 `restore()`，使用包缓存；
**不管理 R 版本、Pandoc 和系统库**。

### 2.7 交付目录生成器

**没有找到**任何成熟项目会产出"服务方编号交付目录"（`1.QC` / `2.Mapping` / … 加每目录 readme 和目录树页）。
`nf-core/rnaseq` 的输出布局是 `fastqc/`、`fq/`、`multiqc/multiqc_report.html`、`pipeline_info/`。
溯源那一半已解决（§2.1），编号目录这一半没有现成件——这部分是自己的代码。
（只搜了 nf-core、MultiQC、Quarto、Snakemake、Nextflow 的报告生成器；"没找到"不等于"不存在"。）

### 2.8 CLI / 编排

- `nf-core/tools` 4.2.2（MIT，2026-11-11）：`rich-click` + `trogon`（自动生成 TUI）+ `questionary` + `pydantic`；
  `pipelines launch` 有 `--command-only`（"Create Nextflow command with params (no params file)"）。
- nf-core 官方文档的范式就是 `nextflow run nf-core/demo -profile test,<docker> --outdir results`；
  rnaseq 3.28.0 的 `utils_nfcore_rnaseq_pipeline` 会调 `checkProfileProvided(nextflow_cli_args)`，
  并警告 "nf-core pipelines do not accept positional arguments"。
- **结论：我们的 CLI 应当生成 params 文件后 exec `nextflow run`，不要重新实现编排。**
- nf-core 的 arm64 文档讲的是 **Bioconda 上的 linux/arm64**，不是 Apple Silicon 专门说明。

### 2.9 Bioconductor 官方 workflow（当参考，不当依赖）

| 包 | 版本 | 许可证 | 运行期联网 |
|---|---|---|---|
| DESeq2 | 1.54.1 | LGPL (>=3) | — |
| edgeR | 5.0.0 | GPL (>=2) | — |
| limma | 4.0.0 | GPL (>=2) | — |
| clusterProfiler | 4.22.1 | Artistic-2.0 | 部分（org.*.eg.db 离线；KEGG / 在线 GO / MSigDB 需联网） |
| fgsea | 1.40.0 | MIT + file LICENCE | — |
| tximport | 1.42.0 | LGPL (>=2) | — |
| RNAseq123 | 1.38.0 | Artistic-2.0 | **是**（`limmaWorkflow.R` 第 12–13 行 `download.file("https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE63310…")`） |
| rnaseqGene | 1.38.0 | Artistic-2.0 | **否**（vignette 脚本里没有 http/url/download 调用，用自带的 `airway`） |
| RnaSeqGeneEdgeRQL | 1.38.0 | Artistic-2.0 | **是**（下载 GSE60450；`url("http://bioinf.wehi.edu.au/MSigDB/v7.1/Mm.c2.all.v7.1.entrez.rds")`） |
| EGSEA123 / rnaseqDTU / BP4RNAseq / ExpHunterSuite | — | — | 未检查 |

`rnaseqGene` 是唯一已核实可完全离线运行的官方 workflow。

## 3. 差异 / 富集展示用的候选数据集

要求（作者给的）：有重复样本、公开许可清晰、16 GB 机器上能用 salmon 等轻量方式处理、
不需要建人类或小鼠的大型索引。下面三个都不需要建索引（直接给计数矩阵）。

| | 候选 1（推荐） | 候选 2 | 候选 3 |
|---|---|---|---|
| 来源 | differentialabundance `test_full` 的小鼠 featureCounts 矩阵 | Bioconductor `fission` 1.34.0 | Bioconductor `airway` 1.34.0 |
| 物种 | 小鼠 | 裂殖酵母 *S. pombe* | 人（细胞系） |
| 规模 | 52,636 基因 × 24 样本（矩阵 26 列 = `Geneid` + `gene_name` + 24 样本列） | 36 样本 = 2 菌株 × 6 时间点 × n=3 | 8 样本 = 4 细胞系 × dex，配对 |
| 实验设计 | 2×2×2：基因型 WT/KO × 处理 Control/Treated × 时间 1H/16H，**每格 n=3**，批次 b1/b2/b3；自带 2 个 contrast，其中基因型那个带 `blocking_factors: ["batch"]` | 2×6×3 | 4×2 配对，n=4 |
| 体积 | 矩阵 4,724,309 B + 样本表 3,353 B + contrasts 233 B + GTF 27,787,599 B（gz）+ 小鼠 Hallmark GMT 47,905 B（50 个基因集）≈ **32.6 MB** | tarball 437,337 B | tarball 24,756,330 B |
| 许可证 | 仓库 MIT；**矩阵自身的许可证与来源未核实** | 包 LGPL；源数据 GEO GSE56761；源论文 CC BY | 包 LGPL；源论文 CC BY；人源 Hallmark GMT 48,651 B 已在 nf-core test-datasets |
| 优点 | 唯一自带 contrasts + GMT + GTF 的现成组合；n=3 且带批次列，能演示阻塞因子；纯计数输入，不建索引 | 许可证最干净、体积最小、重复数最足（每格 n=3） | 辨识度最高，文献里最常见 |
| 缺点 | 矩阵 2022-10-28 由 GitHub 用户 WackerO 加入，`test_full.config` 只写 "contributed by Oskar Wacker"；**没有 accession、没有逐数据集许可证** | 裂殖酵母的基因集资源稀少，富集要自己准备 GMT；基因数未核实 | 人源；配对设计 n=4；ID 是 GRCh37 / Ensembl 75 |

候选 1 的数字是本次直接取回文件核实的（矩阵、样本表、contrasts 都下载到本地看过；
GTF 用 HEAD 确认 `Content-Length: 27787599`；GMT 取回确认 47,905 B / 50 行）。三点要注意：

- 矩阵、样本表、contrasts 来自 `nf-core/test-datasets` 的 `differentialabundance` 分支；
  **GTF 来自 `ftp.ensembl.org/pub/release-81/gtf/mus_musculus/Mus_musculus.GRCm38.81.gtf.gz`**，
  不是固定 commit 的 test-datasets，运行期要联网。
- 矩阵的 24 个样本列名是 `Sample1`–`Sample24`，与样本表 `Secondary Name` 一一对应、无重复，
  但**列顺序与样本表行顺序不同**（矩阵前几列是 `Sample7`、`Sample12`、`Sample6`、`Sample17`），
  适配层必须按名字对齐，不能按列位。
- `conf/test_full.config` 里 `observations_id_col = "Secondary Name"`、`observations_name_col = "Lab ID"`。

需要作者注意的一条：**没有找到任何带明确数据许可证的 GEO / ENA / SRA 数据集**
（GEO 没有许可证字段，ENA 也没有），能核实的只有论文许可证。所以"许可清晰"这一条，
在候选 1 上只能核实到"仓库 MIT"，核实不到"数据本身"。

已排除的选项及原因：

- differentialabundance `test` profile 的数据：只有 top-1000 基因，且**源论文是 CC BY-NC-ND**。
- `yeastRNASeq` 0.52.0：GPL，321 MB，只有 2+2 样本。
- `tximportData`：GPL，100 MB，2 个样本。
- `pasilla` 1.42.0：LGPL，果蝇 3v3，但**源论文没有许可证、不是开放获取**。
- rnaseq 的原核模拟数据：n=2。
- `samplesheet_full.csv`：在 S3 上，不公开。
- GSE50790：Affymetrix 芯片，不是 RNA-seq。
- nf-core test-datasets 里其它物种：没有找到带足够重复的 RNA-seq 数据。
- ampliseq 分支、rnaseq3 分支：与本线无关。

补充一个只有 fastq 的选项（**不推荐**）：nf-core rnaseq 分支的 GSE110004 全套
12 对 PE fastq（SRR6357070–81，4 组 × n=3，约 53 MB，仓库 MIT + 论文 CC BY，PMID 30576656），
但它配的参考只有染色体 I（124 个基因）；要做有意义的差异和富集，必须换成完整 R64 基因组并重建 salmon 索引，
**索引的内存与磁盘需求未核实**。

## 4. 未验证清单

1. 上述所有 `community.wave.seqera.io` 镜像的 arm64 / 多架构状态（**未拉取**，按规则不能拉）。
2. 任何 nf-core 官方关于 Apple Silicon / macOS-arm64 的说明：只找到 Bioconda 的 linux/arm64 页面。
3. 各镜像的**磁盘落盘大小**（只有压缩层合计）。
4. DA 2.0.0 与 dev 分支在 DESeq2 / Quarto 之外的差异。
5. arm64 + Wave 现场构建在本机是否真能成功；`emulate_amd64` 的实际耗时。
6. DA 的运行耗时与内存峰值。
7. Broad GSEA 4.3.2 CLI 运行期是否需要联网（Bioconda 标 noarch，但运行行为未查）。
8. `quartonotebook` 弃用后 DA 2.0.0 实际引用的模块版本，以及 DA 后续是否迁移到 `quarto/notebook`。
9. MultiQC HTML 报告是否完全自包含、可离线查看（文档只说用 Plotly，并把平面图复制到 `multiqc_data/multiqc_plots`）。
10. `EGSEA123`、`rnaseqDTU`、`BP4RNAseq`、`ExpHunterSuite` 的运行期联网行为。
11. 社区中文 Quarto 项目（`sun123zxy/sunquartex`、`quarto-cn-tools`）的许可证与维护状态（GitHub API 配额耗尽，未取到页面）。
12. Quarto / Pandoc / Typst 在 macOS 上的中日韩字体配置（未取到一手文档）。
13. `nf-core/circrna`、`nf-core/dualrnaseq`、`nf-core/provenancereport` 在 main 上的 CHANGELOG（返回空）。
14. 候选 2 `fission` 的基因数（nrow）；候选 1 矩阵的数据来源与许可证。
15. 候选 1 的 GTF（27.8 MB）在本机 8 GiB 虚拟机里是否够用（只是注释用，不建索引）。

## 5. 对 M1–M3 的影响

### 5.1 现在磁盘与镜像的真实状态（只读盘点，2026-12-13）

- colima profile `omicsflow` 的 Docker 里 **0 个镜像、0 个容器、0 个卷**（上一轮 prune 已清空）。
- 宿主机数据卷空闲 **50 GiB**（`/System/Volumes/Data`，460 GiB 中已用 377 GiB）。
- 也就是说：**rnaseq 要复跑必须重拉约 28 GB**（作者已明确外置盘到货前不重拉）；
  DA 试跑要拉的是 DA 自己的镜像，与 rnaseq 那套不重叠。

### 5.2 DA 试跑若获批，拉取量的估算

按 §1.6 的压缩层合计：

- 最小集合（DESeq2 + 容器内 Quarto 报告 + 基础工具：DESeq2 672.0、Quarto 1008.0、r-base 398.4、
  coreutils 58.7、csvtk 52.0、p7zip 51.5、gawk 43.4）≈ **2.3 GB 压缩**
- 加本地 GSEA（+396.1 MB）≈ **2.7 GB 压缩**
- 全功能（含 shinyngs、decoupler、gprofiler2、proteus、affy、atlas、variancepartition、propd、grea）≈ **8.6 GB 压缩**

**这份清单是按镜像逐个加总推出来的，不是 dry-run 的结果**；真正要拉哪些进程，取决于最终启用哪些功能，
需要在拉之前用 `nextflow config` / dry-run 确认。落盘大小一律未实测。
虚拟机磁盘只有 40 GiB，8.6 GB 压缩层落盘后是否装得下也未验证。

### 5.3 需要作者决定的事项

1. **候选数据集选哪个**（§3）。候选 1 的数据许可证核实不到，这一点需要作者知情后再选。
2. **是否批准 DA 试跑并拉镜像**；若批准，按哪个集合拉（最小 2.3 GB / 含 GSEA 2.7 GB / 全功能 8.6 GB）。
3. **arm64 路线**：Wave 现场构建（上游 profile 的做法，未验证）还是 Rosetta 模拟 amd64（慢，但确定能跑）。
4. **gprofiler2 是否禁用**（运行期必须联网 `biit.cs.ut.ee`）。
5. **nf-prov 用 1.7.x（配我们钉的 Nextflow 26.04.9）还是把 Nextflow 升到 ≥26.10 用 1.8.x**。
6. **是否需要 edgeR**（DA 不提供，只能单独调 nf-core `edger/differential` 模块）。

### 5.4 不需要等镜像、现在就能做的部分

- M2 的交付目录规范与 manifest 字段定义（纯文件与约定）。
- rnaseq → DA 的矩阵适配脚本（输入输出都是本地文件）。
- 结果标准化接口（计数矩阵 / 样本信息表 / 差异结果表的列名与格式）。
- M3 的中文报告层设计（Quarto `lang: zh` + MultiQC custom content 的配置面）。
- 用合成计数矩阵做的已知结果测试。

## 6. 网络问题

- `raw.githubusercontent.com` 从本机用 Python urllib 与 curl 都间歇性读超时（一个 235 B 的文件 6 秒超时失败），
  而 `cdn.jsdelivr.net` 同一文件 1.71 秒成功。本次调研的抽查因此全部走 jsDelivr。
- `quay.io` API 匿名返回 401，取不到镜像元数据。
- Docker Hub 不可达；`quay.io` 与 `community.wave.seqera.io` 可达。
- GitHub API 匿名配额在调研后期耗尽，§4 里第 11、13 项因此未能核实。
- `fetch_testdata.py` 的 registry 重生因此变慢（每个文件先在 raw 上超时，再回退 jsDelivr）。
