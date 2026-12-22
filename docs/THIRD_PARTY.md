# 第三方组件与数据登记（THIRD_PARTY）

登记规则见 `../DOUBAO_COMMON_RULES.md` §4.6：名称、地址、版本或提交哈希、许可证、下载日期、用途、是否并入本仓库。
"并入"指代码或数据被复制进本仓库；只作为依赖安装的记为"否（依赖）"。

## 1. 分析与渲染依赖（只安装，不复制代码）

| 名称 | 地址 | 版本 | 许可证 | 记录日期 | 用途 | 并入 |
|---|---|---|---|---|---|---|
| PyDESeq2 | <https://github.com/scverse/PyDESeq2>（PyPI `pydeseq2`） | 0.7.0 | MIT | 2026-12-13 | 默认差异分析引擎 | 否（依赖） |
| gseapy | <https://github.com/zqfang/GSEApy>（PyPI `gseapy`） | 1.3.2 | BSD-3-Clause | 2026-12-13 | 本地 GMT 的 GSEA prerank（离线） | 否（依赖） |
| Jinja2 | <https://github.com/pallets/jinja>（PyPI `jinja2`） | 3.1.6 | BSD-3-Clause | 2026-12-13 | 中文报告与目录树页面模板 | 否（依赖） |
| matplotlib | <https://github.com/matplotlib/matplotlib>（PyPI `matplotlib`） | 3.11.2 | matplotlib 许可（PSF 风格） | 2026-12-13 | PCA、样本距离、火山图、MA 图、富集条形图、热图上方的分组色条 | 否（依赖） |
| adjustText | <https://github.com/Phlya/adjustText>（PyPI `adjustText`） | 1.4.0 | MIT（Copyright (c) 2017 Ilya Flyamer） | 2026-12-14 | 火山图基因标签避让（只调用 `adjust_text`，不复制代码） | 否（依赖） |
| seaborn | <https://github.com/mwaskom/seaborn>（PyPI `seaborn`） | 0.13.2 | BSD-3-Clause | 2026-12-14 | Top 差异基因标准化表达热图（只调用 `sns.heatmap`，不复制代码） | 否（依赖） |
| formulaic | <https://github.com/matthewwardrop/formulaic>（PyPI `formulaic`） | 1.2.2 | MIT | 2026-12-14 | 多因素设计：用 `model_matrix` 构造设计矩阵并检查秩（PyDESeq2 用的同一个公式后端） | 否（依赖） |
| scikit-learn | <https://github.com/scikit-learn/scikit-learn>（PyPI `scikit-learn`） | 1.10.0 | BSD-3-Clause | 2026-12-16 | 代谢组 PLS-DA 交叉验证（StandardScaler / PLSRegression / StratifiedKFold，只调用，不复制代码） | 否（依赖） |
| PyYAML | <https://github.com/yaml/pyyaml>（PyPI `pyyaml`） | 6.0.4 | MIT | 2026-12-13 | 读写 `design.yaml` / `contrasts.yaml` | 否（依赖） |
| pydantic | <https://github.com/pydantic/pydantic>（PyPI `pydantic`） | 2.14.4 | MIT | 2026-12-16 | 项目配置模型与校验（`omicsflow/project.py`） | 否（依赖） |
| numpy | <https://github.com/numpy/numpy>（PyPI `numpy`） | 2.5.5 | BSD-3-Clause AND 0BSD AND MIT AND Zlib AND CC0-1.0 | 2026-12-16 | 数值计算（直接导入） | 否（依赖） |
| scipy | <https://github.com/scipy/scipy>（PyPI `scipy`） | 1.18.1 | BSD-3-Clause | 2026-12-16 | 统计与距离计算（直接导入） | 否（依赖） |
| pandas | <https://github.com/pandas-dev/pandas>（PyPI `pandas`） | 3.1.2 | BSD-3-Clause | 2026-12-16 | 表格读写与处理（直接导入） | 否（依赖） |
| Python 标准库 argparse | — | 随 Python 3.13 | PSF | 2026-12-13 | 命令行 | 否（标准库） |

全部 55 个已安装第三方 Python 发行包的逐项商用/再分发/租用出售许可矩阵见 `docs/LICENCE_AUDIT.md` §2。

版本、许可证与轮子体积的实查方式见 `docs/research/BORROW_LIST_M1.md` §1。

## 2. 流程与插件（只调用，不复制代码）

| 名称 | 地址 | 版本 | 许可证 | 记录日期 | 用途 | 并入 |
|---|---|---|---|---|---|---|
| nf-core/rnaseq | <https://github.com/nf-core/rnaseq> | 3.28.0 | MIT | 2026-12-13 | 上游质控/比对/定量；本仓库只提供 `scripts/nf`、`workflows/run_nfcore.sh` 与资源上限配置 | 否（调用） |
| nf-core/differentialabundance | <https://github.com/nf-core/differentialabundance> | 2.0.0 | MIT | 2026-12-13 | 可选差异分析引擎（门 G2 之后） | 否（调用） |
| nf-prov | <https://github.com/nextflow-io/nf-prov> | 1.7.0 | Apache-2.0 | 2026-12-13 | 溯源（BCO + Workflow Run RO-Crate）；只提供 `workflows/config/provenance.config`，**端到端未验证** | 否（配置） |
| Nextflow | <https://github.com/nextflow-io/nextflow> | 26.04.9 | Apache-2.0 | 2026-12-13 | 流程引擎；由 `scripts/nf` 钉版本 | 否（调用） |
| DESeq2 | <https://bioconductor.org/packages/DESeq2/> | 1.52.0（本机 R 4.6.1） | LGPL (>= 3) | 2026-12-16 | **可选**：`omicsflow consistency` 的参考引擎之一（OP 2.3 引擎一致性对照）；由 `scripts/consistency/run_engine.R` 通过 `Rscript` 作为本机独立工具调用，不并入代码、不作为依赖、不随仓库分发；缺 R/DESeq2 时该子命令报 `E_CONSISTENCY` | 否（只调用） |
| edgeR（另依赖 limma 3.68.5、statmod 1.5.2、locfit 1.5.9.12，均为 GPL 系） | <https://bioconductor.org/packages/edgeR/> | 4.10.7（本机 R 4.6.1） | GPL (>= 2) | 2026-12-16 | **可选**：`omicsflow consistency` 的第二个参考引擎（TMM + quasi-likelihood F 检验）；调用方式同上，不并入代码 | 否（只调用） |
| agent-crosscheck | <https://github.com/yuhangzhang068-afk/agent-crosscheck> | 0.2.0（提交 `edae45fcf633d197bd59bc6e1f68f316abd6c749`；CI 内置 vendor 仍为 0.1.0 `e1e451b`） | MIT | 2026-12-16 | **可选**：`omicsflow demo` 第 8 步与 `omicsflow gate` 用它的 `verify` 与 `heuristic-baseline` 核对本流程报告里的数字与数据文件是否一致；克隆到 `.cache/vendor/agent-crosscheck`（或 `CROSSCHECK_DIR` 指定）；0.2.0 校验 `comparison/unit/asserts_direction/design/statistic` 结构化字段，旧 0.1.0 会拒绝；纯标准库，不作为依赖安装，不改它的代码 | 否（只调用，不并入） |

| ANCOMBC | <https://bioconductor.org/packages/ANCOMBC/> | 2.14.0（本机 R 4.6.1） | Artistic-2.0 | 2026-12-16 | **可选**：`omicsflow amplicon` 差异丰度方法之一（ANCOM-BC2）；由 `scripts/amplicon/run_da_methods.R` 通过 `Rscript` 本机独立调用，不并入代码 | 否（只调用） |
| Maaslin2 | <https://bioconductor.org/packages/Maaslin2/> | 1.26.0（本机 R 4.6.1） | MIT + file LICENSE | 2026-12-16 | **可选**：`omicsflow amplicon` 差异丰度方法之一（CLR + LM）；调用方式同上 | 否（只调用） |
| MicrobiomeStat（`linda`） | <https://bioconductor.org/packages/MicrobiomeStat/> | 1.4（本机 R 4.6.1） | GPL-3 | 2026-12-16 | **可选**：`omicsflow amplicon` 差异丰度方法之一（LinDA）；GPL-3 只做本机独立工具调用，不并入代码、不随仓库分发 | 否（只调用） |
| ALDEx2 | <https://bioconductor.org/packages/ALDEx2/> | 1.44.0（本机 R 4.6.1） | GPL (>= 3) | 2026-12-16 | **可选**：`omicsflow amplicon` 差异丰度方法之一（CLR Monte-Carlo t 检验）；调用方式同上，不并入代码 | 否（只调用） |
| fgsea | <https://github.com/alserglab/fgsea>（Bioconductor `fgsea`） | 1.38.0（本机 R 4.6.1） | MIT + file LICENCE | 2026-12-19 | **可选参考**：`scripts/references/rnaseq_enrichment_ref.R` 的 `fgseaMultilevel` GSEA 数值对照（主实现为 gseapy 离线 GMT）；由 `Rscript` 调用，不并入代码 | 否（只调用） |
| clusterProfiler | <https://bioconductor.org/packages/clusterProfiler/> | 4.20.3（本机 R 4.6.1） | Artistic-2.0 | 2026-12-19 | **可选参考**：`scripts/references/rnaseq_enrichment_ref.R` 的 `enricher` ORA 对照，及 `scripts/figures/rnaseq_wgcna.R` 可选富集路径；由 `Rscript` 调用，不并入代码 | 否（只调用） |
| GSVA | <https://bioconductor.org/packages/GSVA/> | 2.6.15（本机 `.cache/Rlib`，不入库） | Artistic-2.0 | 2026-12-19 | **可选参考**：`scripts/references/pathway_activity_ref.R` 的 `GSVA::gsva(ssgseaParam(normalize=TRUE))` 对照；缺包回退 base R；不随仓库分发 | 否（只调用/本地缓存） |
| decoupleR | <https://bioconductor.org/packages/decoupleR/> | 2.17.0（本机 `.cache/Rlib`，不入库） | GPL-3 + file LICENSE | 2026-12-19 | **可选参考**：`scripts/references/tf_activity_ref.R` 的 `decoupleR::run_ulm` 对照；GPL-3 只做本机独立 Rscript 调用，不并入代码、不随仓库分发；缺包回退 base R | 否（只调用/本地缓存） |
| WGCNA | <https://cran.r-project.org/package=WGCNA> | 1.74（本机 R 4.6.1，另依赖 dynamicTreeCut 1.63.1） | GPL (>= 2) | 2026-12-19 | **可选引擎**：`scripts/figures/rnaseq_wgcna.R` 的 8.WGCNA 模块/性状/枢纽网络计算；`scripts/references/wgcna_ref.R` 用 base R SVD + WGCNA adjacency 独立复核；GPL 只做本机独立 Rscript 调用，不并入代码、不随仓库分发 | 否（只调用） |
| MOFA2 | <https://bioconductor.org/packages/MOFA2/> | 1.22.1（本机 `.cache/Rlib`，不入库） | LGPL-3.0（LICENSE 文件实查） | 2026-12-19 | **仅安装检测**：`scripts/references/multiomics_deep_ref.R` 仅检查包状态（`package_installed_backend_not_run`），未实际运行后端；Python 侧 SVD 为主路径；不随仓库分发 | 否（只检测/本地缓存） |
| ComplexHeatmap | <https://bioconductor.org/packages/ComplexHeatmap/> | 2.28.0（本机 R 4.6.1） | MIT + file LICENSE | 2026-12-19 | **候选未调用**：已安装但当前热图走 pheatmap / `omicsflow_plate`；仅评估，不引入主链 | 否（未调用） |
| mixOmics | <https://bioconductor.org/packages/mixOmics/> | 6.36.0（本机 R 4.6.1） | GPL (>= 2)（Bioconductor DESCRIPTION）/ AGPL-3.0（GitHub 仓库 LICENSE，两处不一致，按更保守处理） | 2026-12-19 | **可选参考**：`scripts/references/multiomics_deep_ref.R` 的 DIABLO `block.splsda` 对照、`scripts/figures/make_figures.R` 的 PLS-DA VIP 与 `scripts/gate/export_r_datasets.R` 的 nutrimouse 导出；AGPL/GPL 只做本机独立 Rscript 调用，不并入代码、不随仓库分发 | 否（只调用） |

| impute | <https://bioconductor.org/packages/impute/> | 1.86.0（本机 R 4.6.1） | GPL-2 | 2026-12-16 | **仅验证参考**：`scripts/metabolomics/reference_check.R` 通过 `Rscript` 本机调用 `impute.knn` 做 KNN 插补 RMSE 对照；不并入代码、不作为依赖、不随仓库分发 | 否（只调用） |

## 3. 数据

数据文件的校验值、下载地址与体积在 `omicsflow/datasets/` 下的 `demo_registry.json`、`hallmark_registry.json`、`scale_registry.json` 与 `registry.json` 里逐文件登记；本节只记许可结论。

| 数据 | 来源 | 许可证 | 记录日期 | 用途 | 并入 |
|---|---|---|---|---|---|
| SRP254919 样本表、top-1000 计数矩阵、对比定义（4 个文件中的 3 个） | `nf-core/test-datasets`（`modules` 与 `differentialabundance` 分支，提交哈希见 `demo_registry.json`）；原始数据 SRA SRP254919 / GEO GSE147920 | 仓库 MIT；**数据本身许可未核实，仅用于演示** | 2026-12-13 | 差异分析与富集的演示数据 | 是（`omicsflow/datasets/demo/`，共 56,803 B） |
| MSigDB 小鼠 Hallmark `mh.all.v2022.1.Mm.symbols.gmt`（47,905 B，50 个基因集） | `nf-core/test-datasets` 的 `modules` 分支；原始来源 MSigDB | **CC BY 4.0**（MSigDB 许可条款，v2022.1 及以上）；版权人 Broad Institute, MIT, Regents of the University of California | 2026-12-13 | 离线 GSEA 的基因集 | 是（`omicsflow/datasets/demo/`） |
| MSigDB 人源 Hallmark `h.all.v2023.2.Hs.symbols.gmt`（48,690 B，50 个基因集） | MSigDB 官方数据站 `data.broadinstitute.org/gsea-msigdb/msigdb/release/2023.2.Hs/`；原始来源 MSigDB | **CC BY 4.0**（MSigDB 许可条款，v2022.1 及以上；H 集合不含 KEGG / BioCarta / STKE 的附加限制）；版权人 Broad Institute, MIT, Regents of the University of California | 2026-12-14 | `omicsflow enrichment --organism human` 的离线 GSEA 基因集 | 是（`omicsflow/datasets/`，登记在 `hallmark_registry.json`） |
| MSigDB C5 GO Cellular Component / Molecular Function / Biological Process（2023.2，Homo sapiens 与 Mus musculus symbols，6+2 个 GMT） | MSigDB 官方数据站 `data.broadinstitute.org/gsea-msigdb/msigdb/release/`；许可页 gsea-msigdb.org/gsea/msigdb_license_terms.jsp | **CC BY 4.0**（MSigDB 许可条款 v2022.1 及以上；基因集来自 Gene Ontology，CC BY 4.0） | 2026-12-16 | `omicsflow enrichment --gene-set go:cc|go:mf|go:bp --organism mouse|human` 的离线 GSEA 基因集；CC/MF 入库（单文件 <1 MB），BP 约 5 MB 不入库，`omicsflow genesets fetch` 下载并校验 sha256；版本与校验值在 `omicsflow/datasets/genesets_registry.json`（见 `docs/GENESETS.md`） | 部分（CC/MF；BP 否） |
| KEGG PATHWAY | <https://www.kegg.jp/kegg/legal.html> | — | 受版权保护 (c) Kanehisa Laboratories；商业使用需 Pathway Solutions 许可，再分发受限 | 2026-12-16 | **不内置、不自动下载**（`gene_set: kegg` 被拒绝）；只支持用户把自己有权使用的本地 GMT 用 `--gmt` 接入 | 否 |
| STRING v12.0 mouse protein links 紧凑缓存（`.cache/genesets/string_mouse_v12.0_ppi.tsv.gz`，201860 边，combined_score>=700，gene symbols） | <https://string-db.org/>；下载 `https://stringdb-downloads.org/download/protein.info.v12.0/10090.protein.info.v12.0.txt.gz` 与 `.../protein.links.v12.0/10090.protein.links.v12.0.txt.gz`；许可 <https://string-db.org/cgi/access.pl>；版本页显示 12.0 为 2023-07-26 至 2026-09-29 | v12.0 | **CC BY 4.0**（允许含商业使用，须署名 STRING 并注明改动） | 2026-12-19 | `scripts/fetch_extra_genesets.py --with-ppi` 构建；`omicsflow/rnaseq_enrichment_deep.py` 的 PPI 图/表（可选缓存；缺失或无匹配时退回本地共表达/通路回退并标注“非 STRING”） | 否（缓存不入库、不随仓库/交付包分发） |
| CollecTRI TF-target regulon 缓存（`.cache/advanced_data/collectri_<human\|mouse>.tsv`，human 62411 边 / mouse 39521 边） | OmniPath interactions API（`datasets=collectri`）；上游 <https://github.com/saezlab/CollecTRI>；许可页 <https://omnipathdb.org/info> | OmniPath live snapshot（上游 commit `d2a2049e`，2026-11-26） | 仓库代码 GPL-3.0；regulon 数据 README 标注 freely available for research use；组成资源保留 pypath resources.json 原始许可 | 2026-12-19 | `scripts/fetch_advanced_data.py` 抓取并校验 sha256/字节；`omicsflow/rnaseq_tf_activity.py` 的 TF 活性（ULM/WME）先验（可选缓存；缺失则跳过）；**商业使用/再分发前须逐资源复核授权** | 否（缓存不入库、不随仓库/交付包分发） |
| airway 1.32.0 / GEO GSE52778 公开自测缓存（`.cache/Rlib/airway`；`.cache/public_airway/airway_counts.tsv`，63677×10） | <https://bioconductor.org/packages/3.23/data/experiment/html/airway.html>；GEO <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778> | 1.32.0（Date/Publication 2026-05-05） | 包 LGPL；GEO 数据再分发条款未单独声明 | 2026-12-19 | 仅本机公开自测/参考（已知真值与 GEO 公开数据自测）；`datasets/gate_registry.json` 仍列 deferred/pending_approval，未纳入默认 gate | 否（本地缓存，不入库、不随仓库/交付包分发；商业/再分发待作者确认） |
| nf-core/rnaseq 3.28.0 官方 `test` profile 的 22 个输入文件（30.6 MB） | `nf-core/test-datasets`（`rnaseq` 分支） | 仓库 MIT；数据本身许可未核实 | 2026-12-13 | 上游流程的测试输入；**不入库**，按 `omicsflow/datasets/registry.json` 运行时下载 | 否 |
| O19 RNA-seq 公开计数矩阵与样本表（4,724,309 B / 12 样本） | nf-core/test-datasets `differentialabundance` 分支公开测试数据（本地已登记缓存 `.cache/o19`） | 仓库 MIT；底层次级实验数据许可未单独核实，仅用于非商业公开流程验收 | 2026-12-16 | `omicsflow gate` 的 RNA-seq 公开验收数据集 `rnaseq_o19`；原始文件不入库，gate 只读本地登记缓存 | 否 |
| 16S dietswap 数据集导出版（130 特征 × 222 样本，AAM 123 / AFR 99） | R 包 `microbiome` 1.34.0 `data(dietswap)`；O'Keefe et al. 2015 Nat Commun doi:10.1038/ncomms7342；Dryad doi:10.5061/dryad.1mn1n | `microbiome` 包 BSD-2-Clause；数据再分发条款需另行核实；本仓库只存导出脚本与脚本产出的验收交付包，不存原始数据 | 2026-12-16 | `omicsflow gate` 的 16S 公开验收数据集 `amplicon_dietswap` | 否（导出脚本；`benchmark_pack/` 含公开导出表，内部试用） |
| 代谢组 nutrimouse 数据集导出版（21 脂质 × 40 小鼠） | R 包 `mixOmics` 6.36.0 `data(nutrimouse)`；Martin et al. 2007 Hepatology | `mixOmics` 包 Bioconductor DESCRIPTION 为 GPL (>= 2)，GitHub 仓库 LICENSE 为 AGPL-3.0（两处不一致，按更保守处理，仅本机 Rscript 调用）；数据集原始条款未单独声明；本仓库只存导出脚本不存原始数据 | 2026-12-16（2026-12-19 复核许可） | `omicsflow gate` 的代谢组公开验收数据集 `metabolomics_nutrimouse` | 否（导出脚本；`benchmark_pack/` 含公开导出表，内部试用） |

## 4. 未并入、只做评估的组件

| 名称 | 许可证 | 说明 |
|---|---|---|
| nf-core/provenancereport 1.0.1 | MIT | 需要自己的 Quarto 镜像，暂缓 |
| nf-core/ampliseq 3.2.0 | MIT | 上游 FASTQ→ASV 流程需 Nextflow/Docker/conda，本机 Docker 未批准未运行；本项目输入为 feature×sample 表，仅参考下游模块规范/命名 |
| MultiQC 1.35 | GPL-3.0-or-later | 只作为 rnaseq 上游自带报告使用，不复制其代码 |
| ClusterGVis 0.99.12 | MIT + file LICENSE | 未安装未调用；时序/聚类表达图候选（defer） |
| microeco 2.5.0 | GPL-3.0 | 未安装未调用；16S 群落生态/网络候选（defer） |
| ggClusterNet 2.00 | 未声明（DESCRIPTION 为占位符且无 LICENSE） | 许可证不明，拒绝采用 |
| lefser 1.22.0 | Artistic-2.0 | Bioconductor 的 R 版 LEfSe 候选，未安装未调用（defer） |
| iDEP | 未声明/不明确（无 LICENSE，DESCRIPTION 占位） | Shiny Web 应用需服务端/浏览器，与离线单机交付不匹配，拒绝 |
| Hiplot | 学术免费/网站服务条款（无 OSS 许可） | 在线可视化 Web 平台，仅研究参考，拒绝引入 |
| ImageGP | 在线网站免费使用条款；GitHub 代码 MIT | 在线可视化平台，与离线单机交付不匹配，仅版式参考，拒绝引入 |
| sequana-rnaseq 0.22.0 | BSD-3（另标 Other/Proprietary） | 整套 Snakemake 流程，未使用 |
| de_toolkit `BU-Neuromics/de_toolkit` | MIT | **只作报告版式参考**：读它的示例页结构，不安装、不当依赖（需要 R，本机没装） |
