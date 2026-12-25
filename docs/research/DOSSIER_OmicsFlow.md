# DOSSIER — OmicsFlow（组学交付引擎）前期调研

> 依据：`_briefs/standards/11_前期调研规范.md` 第 3 节（7 部分）与第 4 节硬规则。
> 任务卡：`_briefs/quota_burn/R1_MiniMax_OmicsFlow调研.md`
> 抓取日期：本报告所有「抓取日期」均为 **2026-12-19**（本会话实际联网打开日）。
> 平台说明：本次调研期间，reddit.com 直连被拦、Biostars/SEQanswers 被 Cloudflare 挑战、知乎/小红书/淘宝等需登录态或反爬。凡打不开或未打开的一律在 **附录 B** 如实标注，不凭记忆补写。
> 只抄页面上有的数字；成熟度只写可核事实（最近推送/发布日、星标、评分、教程计数等）。

---

## 1. 需求清单：OmicsFlow 要成功最需要的 10 样东西

| # | 需求 | 为什么必要（依据见 §4/§5 引文编号） | 落在 PLAN |
|---|---|---|---|
| N1 | **入口 B 能吃原始数据**（FASTQ/mzML/原始矩阵→真实公认工具链跑完） | 客户交付的信任起点是「原始数据到报告可复现」；公开流程社区亦以「from raw reads to community analyses」为交付单位 [E-S3-04] | O2 |
| N2 | **交付包顶层六件套 + 每层 README 六段** | 社区对模块结构的要求已明确到「requires `main.nf`, `meta.yml`, `README.md`」[E-S2-12]；交付目录结构本身就是被反复讨论的痛点 | O4、O9a |
| N3 | **QC 与不确定性诚实呈现**（不粉饰、含失败与局限） | 「report honestly」是自审规则；下游审计类研究证明「computational reproducibility and external transportability」是独立审计对象 [E-S3-06] | O4、O5、R7 |
| N4 | **每个交付都能一键复现**（run.sh + 版本锁定 + 校验和） | 「Reproducible-by-design」综述指出 FAIR 原则未被真正强制执行是当前最大漏洞 [E-S3-01]；FAIR 要求「(meta)data are associated with detailed provenance」[E-S1-01] | O4、O6、G-TRACE |
| N5 | **公认实现替换自写**（不自己写 DE/富集/校正/聚类） | 「Existing bioinformatics tools are developing rapidly but fail to fully enforce the FAIR principles」[E-S3-01]；R1 原则即「不缩当量、不用下位替代」 | O3、R1 |
| N6 | **图与表符合期刊格式**（PDF + 300dpi PNG、TSV + XLSX、中英 caption） | 交付物最终要进论文 Methods/Supplementary；社区反馈集中在「结果是否可比、能否直接写进文章」[E-S4-03] | O4 |
| N7 | **可解释的差异来源，而非万能解法** | 真实一线痛点：技术选择被当作「personal heuristic being presented as a hard rule」[E-S5-02]；批次/解离等混杂无法事后回归 [E-S5-06] | O3、O4（METHODS 局限段） |
| N8 | **数据上传材料齐备**（GEO/SRA 提交流程、元数据、人类数据知情同意） | SRA 官方明确「Majority of SRA submissions are submitted via SRA Submission Portal Wizard」，且人类数据须有捐赠者同意 [E-S1-03] | O11、O4（DELIVERY_CHECKLIST） |
| N9 | **可用性与专业度并重**（非命令行黑盒，且不牺牲严谨） | 一线用户自述：界面决定工具是否真被采用，「the interface can either make those tools more approachable or become another barrier」[E-S5-04] | O8、G-AES |
| N10 | **方法学文字 + 局限声明 + 引用清单** | 「Reproducibility in biomedical research」指出可复现实践「remain inconsistently implemented」[E-S3-07]；审稿人首先质疑「方法与结果不可追溯」[E-S4-03] | O4、O9a |

---

## 2. 工具与资源台账

> 许可证与成熟度均为页面可核事实（GitHub API `license.spdx_id`、`pushed_at`、`stargazers_count`；GTN 页面教程计数；Europe PMC `citedByCount`）。

### 2.1 S1 专业机构与官方文档

| ID | 名称 | 类型 | 链接 | 许可证 | 成熟度（可核事实） | 用途 | 怎么用 |
|---|---|---|---|---|---|---|---|
| L-01 | GO FAIR Foundation（FAIR 原则与解释） | 标准解读 | https://www.gofair.foundation/ | 页面未声明 | 页面含 R1/F1/A1 等原则及 GO FAIR 解释 | 交付包元数据自检基准 | 逐条对照 R1.1/R1.2/R1.3 |
| L-02 | GA4GH（Global Alliance for Genomics and Health） | 联盟/标准 | https://www.ga4gh.org/ | 页面未声明 | 首页标注「More than 500 organisations connected to genomics」 | 数据共享/可互操作参考框架 | 对照其 Standards 目录设定交付口径 |
| L-03 | NCBI SRA Submission Quick Start | 官方流程文档 | https://www.ncbi.nlm.nih.gov/sra/docs/submit/ | 页面未声明 | 现行 SRA 提交流程说明 | GEO/SRA 上传材料清单 | 按其 Accepted data / Portal Wizard 步骤准备 |
| L-04 | Galaxy 平台首页 | 平台 | https://usegalaxy.org/ | 页面未声明 | meta description：「Galaxy is a community-driven web-based analysis platform for life science research.」 | 「一键直出」的竞品形态参考 | 对照其交互与工具目录 |
| L-05 | Galaxy Training Network (GTN) | 教程社区 | https://training.galaxyproject.org/ | 内容 CC-BY-4.0，框架 MIT | 教程计数：Single Cell 43、Proteomics 41、Microbiome 30、Foundations of Data Science 50、Statistics and ML 37、Assembly 22、Transcriptomics 25、FAIR Data/Workflows 24、Metabolomics 10、Introduction to Galaxy 17、Using Galaxy and Managing your Data 28、Ecology 30 | 「行业默认要有哪些步骤」的可核清单 | 按分类计数反推模态默认项 |
| L-06 | Europe PMC（标准/论文检索 API） | 检索接口 | https://www.ebi.ac.uk/europepmc/webservices/rest/search | 公共服务 | 本次实测可返回 `hitCount` 与题录 | 找方法基准与审计类论文 | 组合 query 检索 |
| L-07 | RO-Crate（工作流数据打包规范） | 规范 | https://w3id.org/ro/crate/1.1/ | 页面未声明 | 本次访问该 URL 返回 `Not Found`，另见 §2.7 的版本页 | 交付包结构候选 | 借用元数据结构，见 §2.7 |

### 2.2 S2 开源社区

| ID | 名称 | 类型 | 链接 | 许可证 | 成熟度（可核事实） | 用途 | 怎么用 |
|---|---|---|---|---|---|---|---|
| L-08 | Nextflow | 流程引擎 | https://api.github.com/repos/nextflow-io/nextflow | Apache-2.0 | 3,555 stars；最近推送 2026-12-19；open issues 437 | 流程编排底座 | `-resume` 续跑、`publishDir`/workflow output DSL 管理产物目录 |
| L-09 | nf-core/rnaseq | 参考流程 | https://api.github.com/repos/nf-core/rnaseq | MIT | 1,421 stars；最近推送 2026-12-15；homepage nf-co.re/rnaseq | bulk RNA-seq 的行业基准 | 入口 B 对照阈值来源 |
| L-10 | MultiQC | QC 汇总 | https://api.github.com/repos/MultiQC/MultiQC | GPL-3.0 | 1,514 stars；最近推送 2026-12-19；open issues 236 | 多样本 QC 汇总报告 | 作为 QC_SUMMARY 的生成器 |
| L-11 | Snakemake | 流程引擎 | https://api.github.com/repos/snakemake/snakemake | MIT | 2,919 stars；最近推送 2026-12-19；open issues 1,135 | 流程引擎备选 | workflow catalog 用法 |
| L-12 | snakemake-workflows/rna-seq-star-deseq2 | 参考流程 | https://api.github.com/repos/snakemake-workflows/rna-seq-star-deseq2 | MIT | 372 stars；最近推送 2026-11-03 | STAR+DESeq2 最小可用流程 | 借鉴目录与参数组织 |
| L-13 | maxplanck-ie/snakepipes | 多组学流程集 | https://api.github.com/repos/maxplanck-ie/snakepipes | license=null（待核实） | 404 stars；最近推送 2026-12-16；open issues 38 | NGS 多模态流程参照 | 只作参照，不直接嵌入 |
| L-14 | seandavi/awesome-single-cell | 清单 | https://api.github.com/repos/seandavi/awesome-single-cell | MIT | 3,904 stars；最近推送 2026-12-08 | 单细胞工具盘点 | 覆盖度核对 |
| L-15 | multitalk/awesome-cell-cell-communication | 清单 | https://api.github.com/repos/multitalk/awesome-cell-cell-communication | MIT | 71 stars；最近推送 2025-06-09 | 细胞通讯工具盘点 | LR/CellPhoneDB 选型参照 |
| L-16 | OmicsML/awesome-deep-learning-single-cell-papers | 清单 | https://api.github.com/repos/OmicsML/awesome-deep-learning-single-cell-papers | Apache-2.0 | 866 stars；最近推送 2025-04-20 | 方法论文清单 | 基准对照 |
| L-17 | facebookresearch/hiplot | 平台 | https://api.github.com/repos/facebookresearch/hiplot | MIT | 2,795 stars；**archived=true**；最近推送 2024-01-10 | 中文生信可视化平台参照 | 只作形态参照（已归档，见盲区 B-04） |
| L-18 | iDEP-SDSU/idep | 平台 | https://api.github.com/repos/iDEP-SDSU/idep | license=null（待核实） | 140 stars；最近推送 2026-12-01；open issues 70 | 差异表达 + 通路一站式 | 交付「一键直出」的形态参照 |
| L-19 | xia-lab/MetaboAnalystR | R 包 | https://api.github.com/repos/xia-lab/MetaboAnalystR | license=NOASSERTION（待核实） | 420 stars；最近推送 2026-12-14；open issues 112 | 代谢组统计分析 | 代谢模态首选 |
| L-20 | xia-lab/MicrobiomeAnalystR | R 包 | https://api.github.com/repos/xia-lab/MicrobiomeAnalystR | license=NOASSERTION（待核实） | 134 stars；最近推送 2026-12-14；open issues 30 | 微生物组统计 | 16S 模态统计参照 |
| L-21 | Bioconductor/workflows | CI 流程 | https://api.github.com/repos/Bioconductor/workflows | MIT | 0 stars；创建 2026-07-23；最近推送 2026-12-18 | 包检查流程 | 参考其检查项设计自检 |
| L-22 | openbiox/UCSCXenaShiny | R 包 | https://api.github.com/repos/openbiox/UCSCXenaShiny | GPL-3.0 | 104 stars；最近推送 2026-12-19 | 交互式数据探查 | 交互层参考 |
| L-23 | nf-core/rnaseq issue/PR 集 | 踩坑证据 | https://api.github.com/search/issues?q=repo%3Anf-core%2Frnaseq+label%3Abug+comments%3A%3E5 | — | total_count 61 | 真实失败模式 | 见 §4 引文 |
| L-24 | nextflow issue/PR 集 | 踩坑证据 | https://api.github.com/repos/nextflow-io/nextflow/issues?state=all&per_page=10&sort=comments | — | 含 output DSL、module system 等设计讨论 | 产物目录与模块管理设计 | 见 §4 引文 |

### 2.3 S3 论文、综述与基准（Europe PMC 实测检索）

| ID | 论文/条目 | 年份 | 期刊/出处 | 可核事实 | 用途 |
|---|---|---|---|---|---|
| L-25 | Reproducible-by-design: Romics Processor（FAIR 生态） | 2026 | bioRxiv 预印本 PPR1279865 | 「fail to fully enforce the FAIR principles」 | 多组学交付的溯源封装范式 |
| L-26 | Advancing cross-domain integration and semantic technologies（19th Int. Symp. Integr. Bioinformatics 专刊导言） | 2026 | J Integr Bioinform 22(4) | 专刊聚焦 FAIR 与 RO-Crate | 交付包结构的标准依据 |
| L-27 | Toward trustworthy artificial intelligence in multi-omics | 2026 | Brief Bioinform 27(3) bbag227 | citedByCount 4 | 可信度三支柱与 model-card 报告 |
| L-28 | Reproducibility in biomedical research | 2026 | Nat Med 32(10) 3564-3577 | 综述 | 可复现实践落地障碍 |
| L-29 | Deployability of published lung adenocarcinoma transcriptomic prognostic signatures: a systematic audit of computational reproducibility and external transportability | 2026 | Transl Lung Cancer Res 15(11) | 审计类研究 | 「可迁移性审计」这一交付物类型 |
| L-30 | Systems Biology and Multi-Omics in Asthma and COPD（系统综述） | 2026 | J Asthma Allergy 19 | 「only 15% of reviewed studies including independent validation cohorts」 | 行业默认项缺口 |
| L-31 | FRED enables standardized FAIR metadata generation and management for omics research | 2026 | Sci Rep 16 23202 | — | 标准化 FAIR 元数据生成 |
| L-32 | scFAIR Consortium: a decentralized hub for single-cell RNA-Seq data standardization and unification | 2026 | bioRxiv 预印本 PPR1248289 | citedByCount 2 | 单细胞标准化生态 |
| L-33 | Ontologies for single-cell experiments | 2024 | BioHackrXiv PPR902761 | — | 单细胞语义层 |
| L-34 | Spatial Omics Technologies in Glioblastoma Research: Principles, Applications, and Best Practices | 2026 | Genes 17(7) 822 | — | 空间模态最佳实践 |
| L-35 | Bioinformatic tools for microbiome analysis: from raw sequences to biological insights | 2026 | Front Microbiol 17 | — | 微生物组工具链综述 |
| L-36 | Bioconductor Workflow for Microbiome Data Analysis: from raw reads to community analyses | 2016 | F1000Res 5 1492 | citedByCount 761 | 交付单位定义（「raw reads 到 community」） |
| L-37 | The Pre-Analytical CEN/TS Standard for Microbiome Diagnostics | 2022 | Nutrients 14(9) 1976 | citedByCount 10 | 16S 前分析标准化盲区 |
| L-38 | Majorbio Cloud: An integrated platform for single-omics and integrated multi-omics analysis of microbiome and metabolome | 2026 | iMetaOmics 3(3) | 美吉（Majorbio）官方论文 | 国内「平台 + 交付」形态标杆 |
| L-39 | 批次效应主题检索命中 | — | Europe PMC query `"batch effects" AND "single-cell"` | hitCount 24,339 | 批次校正方法基准池 |
| L-40 | 单细胞整合基准主题检索 | — | Europe PMC query `"single-cell" AND "benchmark" AND "integration" AND "review"` | hitCount 7,365 | 整合方法对比池 |

### 2.4 S4 专业人士与专业社区（Reddit r/bioinformatics 快照镜像）

> 说明：reddit.com 直连被拦，本节全部取自镜像 `reddit.sentinel-team.org`，属该站对 r/bioinformatics 的**历史快照**，快照时间已在引文中逐条注明，原帖用户名保留。

| ID | 快照 | 快照时间 | 帖子数 | 主题 |
|---|---|---|---|---|
| L-41 | r/bioinformatics 时间轴页 | 列出 169 个快照 | 169 快照 / 1,819 帖 | 总量统计（169 Snapshot Moments、1819 Total Posts Captured） |
| L-42 | 快照 2026-08-07 | 2026-08-07 09:08:12 UTC | 33 帖 | 代码复核、AI 代码、界面可用性、scRNA 整合方法选择 |
| L-43 | 快照 2026-09-05 | 2026-09-05 12:36:47 UTC | 37 帖 | snATAC 共识峰「经验阈值 vs 文档标准」 |
| L-44 | 快照 2026-10-02 | 2026-10-02 22:00:34 UTC | 28 帖 | ONT split alignment 判读 |
| L-45 | 快照 2026-04-09 | 2026-04-09 17:58:00 UTC | 36 帖 | AlphaFold 预测的可信性边界 |
| L-46 | 快照 2026-02-21 | 2026-02-21 03:44:21 UTC | 44 帖 | 会议投稿评审中的「方法不可追溯」 |

### 2.5 S5 大众与用户声音

| ID | 来源 | 类型 | 链接 | 可核事实 |
|---|---|---|---|---|
| L-47 | iTunes Search API（term=bioinformatics） | 应用商店元数据 | https://itunes.apple.com/search?term=bioinformatics&entity=software&limit=3 | 3 条结果：BioCyc Pathway/Genome DBs（5.0 分 / 2 个评分 / v3.0.6 / 2020-02-25）、Protein Viewer Pro（0 个评分 / v4.2.7 / 2026-10-05）、Genome-Compass（0 个评分 / v4.1.25） |
| L-48 | Reddit 快照镜像（L-42…L-46） | 用户声音 | 同上 5 个快照 URL | 见 §5 逐条引文 |

---

### 2.6 新增 S2 项目原始记录（2026-12-19）

仓库接口给出最近推送日和许可证标识。商用决策还要核对具体版本的许可文件。

| ID | 仓库 | 原始记录 | SPDX | 推送日 | 用途 |
|---|---|---|---|---|---|
| L-49 | nf-core/ampliseq | https://api.github.com/repos/nf-core/ampliseq | MIT | 2026-12-19 | 扩增子入口与参考输出 |
| L-50 | nf-core/scrnaseq | https://api.github.com/repos/nf-core/scrnaseq | MIT | 2026-12-17 | 单细胞入口及定量对照 |
| L-51 | nf-core/spatialvi | https://api.github.com/repos/nf-core/spatialvi | MIT | 2026-12-11 | 空间切片报告结构 |
| L-52 | nf-core/differentialabundance | https://api.github.com/repos/nf-core/differentialabundance | MIT | 2026-12-18 | 差异分析报告目录 |
| L-53 | nf-core/metaboigniter | https://api.github.com/repos/nf-core/metaboigniter | MIT | 2026-12-08 | 质谱预处理参考 |
| L-54 | nf-core/modules | https://api.github.com/repos/nf-core/modules | MIT | 2026-12-19 | 复用流程模块 |
| L-55 | nf-core/tools | https://api.github.com/repos/nf-core/tools | MIT | 2026-12-18 | 核对 nf-core lint 规则 |
| L-56 | rstudio/renv | https://api.github.com/repos/rstudio/renv | MIT | 2026-12-19 | R 库锁定与恢复 |
| L-57 | bioconda/bioconda-recipes | https://api.github.com/repos/bioconda/bioconda-recipes | MIT | 2026-12-19 | 查找二进制包构建条件 |
| L-58 | mamba-org/mamba | https://api.github.com/repos/mamba-org/mamba | BSD-3-Clause | 2026-12-18 | 环境求解 |
| L-59 | satijalab/seurat | https://api.github.com/repos/satijalab/seurat | NOASSERTION | 2026-12-11 | 单细胞整合与标记 |
| L-60 | scverse/scanpy | https://api.github.com/repos/scverse/scanpy | BSD-3-Clause | 2026-12-17 | 单细胞聚类对照 |
| L-61 | scverse/squidpy | https://api.github.com/repos/scverse/squidpy | BSD-3-Clause | 2026-12-16 | 空间邻域分析 |
| L-62 | scverse/anndata | https://api.github.com/repos/scverse/anndata | BSD-3-Clause | 2026-12-18 | 单细胞矩阵交换 |
| L-63 | scverse/scvi-tools | https://api.github.com/repos/scverse/scvi-tools | BSD-3-Clause | 2026-12-15 | 批次整合 |
| L-64 | scverse/mudata | https://api.github.com/repos/scverse/mudata | BSD-3-Clause | 2026-12-18 | 多模态容器 |
| L-65 | scverse/muon | https://api.github.com/repos/scverse/muon | BSD-3-Clause | 2026-12-18 | 多模态样本对齐 |
| L-66 | scverse/spatialdata | https://api.github.com/repos/scverse/spatialdata | BSD-3-Clause | 2026-12-17 | 空间坐标与组织图像 |
| L-67 | immunogenomics/harmony | https://api.github.com/repos/immunogenomics/harmony | NOASSERTION | 2026-10-15 | 批次整合对照 |
| L-68 | scverse/infercnvpy | https://api.github.com/repos/scverse/infercnvpy | BSD-3-Clause | 2026-12-11 | 拷贝数软件对照 |
| L-69 | saeyslab/nichenetr | https://api.github.com/repos/saeyslab/nichenetr | 未声明 | 2026-11-05 | 配体靶基因分析 |
| L-70 | aertslab/pySCENIC | https://api.github.com/repos/aertslab/pySCENIC | GPL-3.0 | 2025-06-26 | 转录调控子评分 |
| L-71 | cole-trapnell-lab/monocle3 | https://api.github.com/repos/cole-trapnell-lab/monocle3 | NOASSERTION | 2026-09-22 | 拟时序 |

### 2.7 官方规范补查（S1，2026-12-19）

- [RO-Crate 1.1](https://www.researchobject.org/ro-crate/specification/1.1/) 补足 L-07。借用结构化元数据组织，六段说明和目录逐文件核对仍由本项目负责。
- [Nextflow Workflows](https://docs.seqera.io/nextflow/workflow) 说明 workflow outputs 如何接替 publishDir，供 P-12 设计使用。
- [renv snapshot](https://rstudio.github.io/renv/reference/snapshot.html) 用于检查锁文件的包选择范围，避免遗漏工作流动态加载的 R 包。

## 3. 四分类总表

### 3.1 直接用（借用，不改）

| 编号 | 项目 | 台账 | 用途 | 许可证注意 |
|---|---|---|---|---|
| D-01 | Nextflow 编排 | L-08 | 六模态流程编排、续跑、产物目录 DSL | Apache-2.0，可商用 |
| D-02 | nf-core/rnaseq 作对照基准 | L-09 | 入口 B bulk 对照阈值 | MIT |
| D-03 | MultiQC | L-10 | 多样本 QC 汇总（QC_SUMMARY） | **GPL-3.0**：作为库调用可，但若修改后随交付分发需评估传染性 → 交付包内只放其产出 HTML/PDF，不改其源码 |
| D-04 | Snakemake | L-11 | 流程引擎备选 | MIT |
| D-05 | MetaboAnalystR | L-19 | 代谢组统计路径 | license=NOASSERTION，**待核实** |
| D-06 | MicrobiomeAnalystR | L-20 | 16S 统计路径 | license=NOASSERTION，**待核实** |
| D-07 | iDEP | L-18 | DE+通路一站式交互范式 | license=null，**待核实** |
| D-08 | GTN 教程目录 | L-05 | 反推每模态默认步骤清单 | CC-BY-4.0（内容）+ MIT（框架） |
| D-09 | Europe PMC 检索 API | L-06 | 交付时给出证据出处 | 公共服务 |

### 3.2 参考借鉴（需改造）

| 编号 | 项目 | 台账 | 借鉴什么 | 需要改造什么 |
|---|---|---|---|---|
| R-01 | Galaxy 交互形态 | L-04 | 工具市场 + 历史记录 + 「分享链接」的交付体验 | 我们的交付是**离线交付包**（目录 + README + Report HTML），不是在线工作台；要做成「客户点开 Report/index.html 即懂」 |
| R-02 | Hiplot 一站式多图面板 | L-17 | 中文用户熟悉的多面板一次呈现 | 该仓库 **archived=true**（最近推送 2024-01-10），只借形态不借代码 |
| R-03 | awesome 清单的组织法 | L-14/L-15/L-16 | 按模态×任务（clustering / dimensionality-reduction / data-integration / cell-cell communication）列工具 | 转为我们的「分析项 ↔ 公认工具 ↔ 交付图」对照表（对应 O1/O3 的 `items_*.yaml`） |
| R-04 | nf-core 模块结构 | L-24（PR #6650） | 「requires `main.nf`, `meta.yml`, `README.md`」+ 每模块 README 的范式 | 我们的每层 README 六段（目的/方法/文件清单/解读指南/注意局限/引用）正是这一范式的加严版 |
| R-05 | workflow output DSL 取代 publishDir | L-24（PR #4784） | 产物目录集中定义在一处 | 用于交付包 `result_tree` 与 `Report/` 的统一生成 |
| R-06 | GA4GH 共享框架 | L-02 | 交付包中「可共享/可互操作」的字段设计 | 落地为 METHODS/QC_SUMMARY 中的资源标识字段 |
| R-07 | RO-Crate 式打包 | L-26 / L-07 | 把「原始数据 → 处理后」整段历史打包成一个制品 | 具体规范本次未读到（附录 B），先按 O4 六件套实现，v2 再评估 |
| R-08 | 美吉 Majorbio Cloud 平台论文 | L-38 | 「单组学 + 整合多组学一体化平台」的国内标杆形态 | 学其平台-交付合流；学其「integrated multi-omics」的产品命名 |

### 3.3 我们没想到的（盲区 B-01 … B-15，均有来源）

> 每条给出「原先没想到什么 + 证据来源」。这是第 3 节的必答部分，也是 G-RESEARCH 里 ≥10 条的达标项。

| 编号 | 盲区 | 证据来源 |
|---|---|---|
| B-01 | **交付物里必须有「失败与不确定」本身**，不只有成功结果 | 审计类论文把「computational reproducibility and external transportability」当作独立研究对象 [E-S3-06]；自审规则 R7「报告诚实」 |
| B-02 | **技术阈值必须是可查文档标准，而不是"经验法则"** | 一线用户花了两个月找不到「mode 200–300 bp」这类阈值的出处，只能怀疑「personal heuristic being presented as a hard rule」[E-S5-02] |
| B-03 | **方法选择要留可写的溯源记录**（谁定的、依据什么） | 会议审稿人抱怨作者「claim weaknesses of other approaches in their introduction, without citing anything」[E-S4-03] |
| B-04 | **平台型工具会突然归档停更**，不能作为依赖 | Hiplot 仓库页面显示 `archived: true`，最近推送 2024-01-10 [L-17] |
| B-05 | **模块/流程目录本身就是交付质量的一部分**（README、meta、版本） | nf-core 模块发布校验明确要求 `main.nf`/`meta.yml`/`README.md` 三件套 [E-S2-12] |
| B-06 | **容器/环境差异会静默毁掉整批结果** | nf-core issue：GPU profile 曾把 `--gpus all` 全局下发，导致 CPU 节点「could not select device driver "" with capabilities: [[gpu]]」[E-S2-10] |
| B-07 | **QC 汇总环节自身会是大规模项目的瓶颈** | issue：92 lanes、约 1.1 亿 reads 的项目里 multiqc 跑 4 小时以上仍失败，日志显示「Found 2077 samples (html)」[E-S2-09] |
| B-08 | **权限/挂载差异会让流程在客户环境失败** | issue：「/bin/bash: line 10: .command.run: Permission denied」[E-S2-07]；另一 issue 报 GCP 下基础容器缺 gunzip/untar 导致失败 [E-S2-08] |
| B-09 | **样本表 schema 校验要写死规则并对外可查** | PR：schema 校验「checks that the FastQ fields have a `.fastq.gz` / `.fq.gz` extension」[E-S2-11] |
| B-10 | **参数散落多处会传播出错**，需集中化 | PR 提议把配置集中，因为「It's difficult to trace options in large workflows」[E-S2-06] |
| B-11 | **群体注释/参考基因组格式转换是常见翻车点** | PR：`--gencode` 需按 `|` 切分 FASTA ID 才能取到 transcript ID [E-S2-05] |
| B-12 | **随机性/方差必须报告，单点指标不足** | 用户质疑论文只报 Pareto coverage/HV 单点值、无置信区间 [E-S5-05] |
| B-13 | **实验批次/解离签名这类混杂常常无法事后回归** | 用户自述「the impact will probably still be there」，因为解离相关基因同时与免疫过程相关 [E-S5-06] |
| B-14 | **前置分析阶段（pre-analytical）也有行业标准，不只是测序后** | CEN/TS 微生物组诊断前分析标准 [L-37] |
| B-15 | **评测/审计类研究本身是可交付物**（可迁移性审计） | Transl Lung Cancer Res 那篇把已发表预后签名的可部署性做成系统审计 [E-S3-06] |

### 3.4 必须自研（每项 ≥3 个已排除候选 + 理由）

**M-01　「诺禾级交付包」的整体编排器（目录骨架 + 六件套生成 + 报告站生成）**
- 排除候选 1：Galaxy（L-04）——在线工作台模型，产出托管在服务端，不产出可下载、可离线归档、可签收的交付目录；且客户要的是"文件包"不是"网站"。
- 排除候选 2：Nextflow `publishDir` / workflow output DSL（L-24 PR #4784）——只解决"产物放哪"，不生成 README/METHODS/QC_SUMMARY/Report/复现说明/客户说明，也不保证每层 README 六段。
- 排除候选 3：Hiplot（L-17）——一站式可视化面板，archived=true，且不产出客户交付包结构。
- 排除候选 4：RO-Crate（L-07）——原链接失败，§2.7 已补查。该规范描述数据包元数据，未规定本项目的"每层 README 六段 + 客户说明"。
- 理由：没有现成工具同时满足「离线交付目录 + 每层 README 六段 + 六件套顶层 + 一键复现」这四条同时成立。

**M-02　「每层 README 六段」的结构化校验器**
- 排除候选 1：nf-core lint / 模块发布校验（PR #6650 的 `main.nf`/`meta.yml`/`README.md` 三件套）——只校验存在性与结构，不校验「六段齐全 + 清单与实际文件一致 + 解读指南非空」。
- 排除候选 2：RO-Crate / FRED（L-31）等 FAIR 元数据工具——面向机器可读元数据，不生成也不校验人读的六段式说明。
- 排除候选 3：sphinx/mkdocs 等文档生成器——可渲染 Markdown，但不会强制"目的/方法/文件清单/解读指南/注意局限/引用"六段与目录实际文件清单一致性。
- 理由：内容契约（语义段位 + 与实际文件的一致性）没有现成实现。

**M-03　「一键直出」的订单编排 + 断点续跑 + 队列 resource-guard**
- 排除候选 1：Nextflow（L-08）——提供 `-resume` 与 executor，但订单语义（选流程、生成交付包、出客户说明、状态页、队列资源守卫）是产品层，不在引擎内。
- 排除候选 2：Snakemake（L-11）——同上，且 workflow catalog 是"别人写的流程集合"，不含"从订单到交付包"的闭环。
- 排除候选 3：nf-core/rnaseq 等参考流程（L-09）——它们是**单模态单次分析**，不是多模态订单服务。
- 理由：产品级编排（订单 → 选流程 → 续跑/重试 → 交付包 + Report + 客户说明 + 状态页）无现成实现。

**M-04　「诺禾目录缺口」自动核对（交付包对标行业目录结构的缺口报告）**
- 排除候选 1：GTN 教程计数（L-05）——提供各模态教程数，可当"默认项清单"来源，但不做缺口比对。
- 排除候选 2：awesome 清单（L-14/L-15/L-16）——按工具列，不按"客户可交付目录"列。
- 排除候选 3：行业样例报告页（诺禾/美吉等官网样例页）——本次多站打不开（附录 B），不能声称已取得可比对的样例结构。
- 理由：缺口比对需要一套"我们的交付目录 vs 行业标准目录"的结构化对照，只能自建；标准侧的样例仍后续补充采。

### 3.5 第 3 节特别问题逐条回答

**Q1　客户拿到交付后最在意什么？**
1. **能不能自己复现**：顶层 `repro/`（run.sh + 版本锁定 + 校验和）与 `SOFTWARE_VERSIONS.tsv`；依据是 FAIR R1.2「(meta)data are associated with detailed provenance」[E-S1-01] 与可复现实践落地障碍综述 [E-S3-07]。
2. **结论能不能直接写进文章**：方法学文字（图注、方法段、局限段）+ 期刊级图格式（PDF + 300dpi PNG）+ 中英 caption [N6]。
3. **数据能不能公开出去**：GEO/SRA 提交流程与元数据材料，人类数据还要有知情同意（[E-S1-03] 明确"Majority of SRA submissions are submitted via SRA Submission Portal Wizard"、人类数据须捐赠者同意）。
4. **每层目录看不看得懂**：每层 README 六段 + 文件清单与实际一致 [E-S2-12]。
5. **出问题时能不能定位**：QC 汇总与失败记录可查 [E-S2-09]。
6. **QC 结论有没有骗人**：批次/解离/污染等混杂必须在 METHODS 局限段写明 [E-S5-06]。

**Q2　最常见的返工原因？**（按本次证据强度排序）
1. **参数与阈值不可追溯**（散落多处、易传播出错）[E-S2-06]；
2. **参考/注释格式不匹配**（gencode 的 `|` 分隔、样本表扩展名与字段完整性）[E-S2-05][E-S2-11]；
3. **环境与权限差异**（容器缺工具、`.command.run` 权限拒绝、GPU flag 全局误下发）[E-S2-07][E-S2-08][E-S2-10]；
4. **QC/汇总环节在大规模项目上超时**（multiqc 4h+ 失败）[E-S2-09]；
5. **随机性与方差没报**（单点指标被质疑）[E-S5-05]；
6. **混杂无法事后回归**（解离签名与生物效应纠缠）[E-S5-06]；
7. **经验阈值被当成硬规则**（共识峰宽度争议）[E-S5-02]。

**Q3　审稿人对生信部分最常见的质疑？**
1. 方法不可追溯、无引用支撑的优劣判断 [E-S4-03]；
2. 结果不可复现/不可迁移（部署性审计针对的正是这一类）[E-S3-06]；
3. 缺外部验证队列——系统综述里「only 15% of reviewed studies including independent validation cohorts」[E-S3-05]；
4. 关键环节只有单点数值、缺方差 [E-S5-05]；
5. AI/自动化生成代码是否被接受、代码是否公开——用户原话「Also are you even supposed to share your code?」[E-S5-03]；
6. 结果被混淆因素污染却未声明（如解离签名）[E-S5-06]。

**Q4　有没有我们没考虑的交付内容？**（清单）
| 交付内容 | 是否在现行清单 | 依据 |
|---|---|---|
| 图的期刊格式（矢量 PDF / 300dpi PNG / 中英 caption） | 已在 O4，需补「期刊版式清单」 | [E-S2-12] 模块/README 契约化先例 |
| 方法学文字（Methods 段落级） | 已在 O4（METHODS.md），需补"逐分析引用" | [E-S1-01] R1.3「(meta)data meet domain-relevant community standards」 |
| 原始脚本 + 版本锁定 + 校验和 | 已在 O4（repro/）、O9（G-BORROW） | [E-S1-01] R1.2 溯源 |
| 复现说明（怎么一键跑起来） | 已在 O4（run.sh），需补"读者视角"措辞 | [E-S3-01] "self-contained digital artifact" |
| GEO/SRA 上传材料 | **清单里缺失**，SRA 提交流程与人类数据同意书 | [E-S1-03] |
| 前分析阶段记录（采样/提取/测序批次信息） | **清单里缺失**，属 pre-analytical 标准 | [L-37] |
| 交付包自身的元数据/许可证（谁可用、何时可用） | **清单里缺失**，FAIR R1.1 明确要求 | [E-S1-01] R1.1 |
| 交付物的数据溯源记录（resource identifier） | **缺失** | [E-S1-02] GA4GH |
| 失败/未通过项的显式记录 | **清单里缺失** | [E-S3-06] |
| 方差/不确定性（bootstrap/重复） | 部分缺失（O3 提及对照阈值，未要求报方差） | [E-S5-05] |

**Q5　哪些分析是行业默认要有而我们清单里没有的？**
> 依据 GTN 教程分类的实际计数（L-05）+ 文献 + issue。

| 缺项 | 证据 | 建议动作 |
|---|---|---|
| **样本表/输入 schema 校验（扩展名、字段完整性、链特异性）** | GTN「Using Galaxy and Managing your Data」28 篇教程；PR #623 的 schema 规则 | O2 增加输入校验器测试用例 |
| **参考基因组/注释版本记录与 ID 一致性检查** | PR #242 gencode 处理 [E-S2-05] | O2/O3 增加注释版本与 ID 映射记录 |
| **前分析阶段元数据（采样、提取、批次）** | CEN/TS pre-analytical 标准 [L-37] | 入口 B 的原始数据清单增加该段 |
| **污染/去污染环节（含 ambient RNA）** | decontX vs CellBender 讨论、污染不均衡导致 pseudobulk DE 结论分歧 [E-S5-07] | scRNA 模态增 ambient 校正对比说明 |
| **多组学整合的基准对照与参数敏感性** | GTN「Foundations of Data Science」50 篇、Europe PMC 整合基准 7,365 命中 [L-40] | O3 的多组学部分加敏感性分析 |
| **生物学验证/独立队列** | 「only 15% of reviewed studies including independent validation cohorts」[E-S3-05] | O7 客户演练加"独立数据集复跑"项 |
| **方差与稳定性报告** | 单点 HV/Pareto 被质疑 [E-S5-05] | O4 的 QC_SUMMARY 增加重复/稳定性字段 |
| **数据公开与再分析材料（accession 号预留）** | SRA 提交流程 [E-S1-03] | O11 订单交付物加 accession 预留位 |

---

## 4. 专业与机构观点摘录（S1–S4，逐字引文）

> 全部为本次实际打开页面上的原文，≤ 60 字，附 URL 与抓取日期（2026-12-19）。

### 4.1 S1 专业机构与官方文档

**E-S1-01**（GO FAIR Foundation，R1 原则页）
> “(meta)data are associated with detailed provenance”
> URL: https://www.gofair.foundation/fair-principles ｜抓取: 2026-12-19

**E-S1-01b**（GO FAIR，R1.1 解释）
> “a license that cannot be found by an agent”
> URL: https://www.gofair.foundation/r1-1 ｜抓取: 2026-12-19

**E-S1-01c**（GO FAIR，R1.2 解释）
> “how the resource was generated, why it was generated”
> URL: https://www.gofair.foundation/r1-2 ｜抓取: 2026-12-19

**E-S1-02**（GA4GH 首页）
> “More than 500 organisations connected to genomics”
> URL: https://www.ga4gh.org/ ｜抓取: 2026-12-19

**E-S1-02b**（GA4GH 首页）
> “Our Strategic Road Map defines strategies”
> URL: https://www.ga4gh.org/ ｜抓取: 2026-12-19

**E-S1-03**（NCBI SRA Submission Quick Start）
> “The SRA accepts genetic data”
> URL: https://www.ncbi.nlm.nih.gov/sra/docs/submit/ ｜抓取: 2026-12-19

**E-S1-03b**（NCBI SRA）
> “make sure that you have consent from the donating individual”
> URL: https://www.ncbi.nlm.nih.gov/sra/docs/submit/ ｜抓取: 2026-12-19

**E-S1-04**（usegalaxy.org）
> “Galaxy is a community-driven web-based analysis platform”
> URL: https://usegalaxy.org/ ｜抓取: 2026-12-19

### 4.2 S2 开源社区（issue/PR 正文）

**E-S2-04**（nf-core/rnaseq PR #1717，3.23.0 发布说明）
> “330 commits, 546 files changed since 3.22.2.”
> URL: https://api.github.com/repos/nf-core/rnaseq/issues/1717 ｜抓取: 2026-12-19

**E-S2-05**（nf-core/rnaseq PR #242，gencode 兼容）
> “Adds --gencode flag which splits the fasta IDs on |”
> URL: https://api.github.com/repos/nf-core/rnaseq/issues/242 ｜抓取: 2026-12-19

**E-S2-06**（nf-core/rnaseq PR #701，配置集中化动议）
> “It's difficult to trace options in large workflows”
> URL: https://api.github.com/repos/nf-core/rnaseq/issues/701 ｜抓取: 2026-12-19

**E-S2-07**（nf-core/rnaseq issue #1554）
> “/bin/bash: line 10: .command.run: Permission denied”
> URL: https://api.github.com/repos/nf-core/rnaseq/issues/1554 ｜抓取: 2026-12-19

**E-S2-08**（nf-core/rnaseq issue #764，GCP 容器缺工具）
> “the container suggested in the untar and the gunzip”
> URL: https://api.github.com/repos/nf-core/rnaseq/issues/764 ｜抓取: 2026-12-19

**E-S2-09**（nf-core/rnaseq issue #420，MultiQC 大数据集）
> “multiqc runs for 4+ hours before failing”
> URL: https://api.github.com/repos/nf-core/rnaseq/issues/420 ｜抓取: 2026-12-19

**E-S2-10**（nf-core/rnaseq PR #1711，GPU flag 全局误下发）
> “The gpu profile set docker.runOptions”
> URL: https://api.github.com/repos/nf-core/rnaseq/issues/1711 ｜抓取: 2026-12-19

**E-S2-11**（nf-core/rnaseq PR #623，样本表 schema）
> “it checks that the FastQ fields”
> URL: https://api.github.com/repos/nf-core/rnaseq/issues/623 ｜抓取: 2026-12-19

**E-S2-12**（nextflow PR #6650，模块系统发布校验）
> “Validates structure”
> URL: https://api.github.com/repos/nextflow-io/nextflow/issues/6650 ｜抓取: 2026-12-19

**E-S2-13**（nextflow PR #4784，workflow output DSL）
> “centralize the definition of published outputs”
> URL: https://api.github.com/repos/nextflow-io/nextflow/issues/4784 ｜抓取: 2026-12-19

### 4.3 S3 论文、综述与基准（Europe PMC 题录正文）

**E-S3-01**（Romics Processor，bioRxiv 2026）
> “fail to fully enforce the FAIR principles”
> URL: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:PPR1279865%20AND%20SRC:PPR&resultType=core&format=json ｜抓取: 2026-12-19

**E-S3-01b**（同上）
> “a self-contained digital artifact”
> URL: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:PPR1279865%20AND%20SRC:PPR&resultType=core&format=json ｜抓取: 2026-12-19

**E-S3-02**（J Integr Bioinform 专刊导言，2026）
> “robust digital infrastructures like RO-Crate”
> URL: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:42576726%20AND%20SRC:MED&resultType=core&format=json ｜抓取: 2026-12-19

**E-S3-03**（Brief Bioinform 多组学可信 AI 综述，2026）
> “structured stability assessments”
> URL: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:42108631%20AND%20SRC:MED&resultType=core&format=json ｜抓取: 2026-12-19

**E-S3-04**（F1000Res 微生物组 Bioconductor 工作流，2016）
> “Bioconductor Workflow for Microbiome Data Analysis”
> URL: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:27508062%20AND%20SRC:MED&resultType=core&format=json ｜抓取: 2026-12-19

**E-S3-05**（J Asthma Allergy 系统综述，2026）
> “15% of reviewed studies including independent validation”
> URL: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:41878747%20AND%20SRC:MED&resultType=core&format=json ｜抓取: 2026-12-19

**E-S3-06**（Transl Lung Cancer Res 部署性审计，2026）
> “a systematic audit of computational reproducibility”
> URL: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:43141303%20AND%20SRC:MED&resultType=core&format=json ｜抓取: 2026-12-19

**E-S3-07**（Nat Med《Reproducibility in biomedical research》，2026）
> “practices that enable reproducible research”
> URL: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:42811190%20AND%20SRC:MED&resultType=core&format=json ｜抓取: 2026-12-19

**E-S3-08**（Front Microbiol 微生物组工具综述，2026）
> “from raw sequences to biological insights”
> URL: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:42621058%20AND%20SRC:MED&resultType=core&format=json ｜抓取: 2026-12-19

**E-S3-09**（iMetaOmics 美吉平台论文，2026）
> “An integrated platform for single‐omics”
> URL: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:PMC13674410%20AND%20SRC:PMC&resultType=core&format=json ｜抓取: 2026-12-19

**E-S3-10**（FRED，Sci Rep 2026）
> “standardized FAIR metadata generation”
> URL: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:42498726%20AND%20SRC:MED&resultType=core&format=json ｜抓取: 2026-12-19

**E-S3-11**（scFAIR Consortium 预印本，2026）
> “a decentralized hub for single-cell RNA-Seq data”
> URL: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:PPR1248289%20AND%20SRC:PPR&resultType=core&format=json ｜抓取: 2026-12-19

### 4.4 S4 专业人士与专业社区（Reddit 快照镜像，原文逐字）

**E-S4-01**（r/bioinformatics 快照，2026-08-07 09:08:12 UTC，用户 u/farsight_vision）
> “I only have myself to check code with”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-08-07T09%3A08%3A12.005153Z ｜抓取: 2026-12-19

**E-S4-02**（同快照，用户 u/Butterscotch4058）
> “how much user interface and user experience design”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-08-07T09%3A08%3A12.005153Z ｜抓取: 2026-12-19

**E-S4-03**（r/bioinformatics 快照，2026-02-21 03:44:21 UTC，会议审稿人）
> “without citing anything”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-02-21T03%3A44%3A21.558745Z ｜抓取: 2026-12-19

**E-S4-03b**（同帖）
> “Benchmark / Ablation - Biological Validation”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-02-21T03%3A44%3A21.558745Z ｜抓取: 2026-12-19

**E-S4-04**（r/bioinformatics 快照，2026-10-02 22:00:34 UTC）
> “reads link to many different chromosomes”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-10-02T22%3A00%3A34.337282Z ｜抓取: 2026-12-19

---

## 5. 大众与用户声音摘录（S5，按主题聚类 + 频次）

### 5.1 采样说明（如实说明，不夸大）

- Reddit 主站直连被拦，本节用镜像 `reddit.sentinel-team.org` 的**历史快照**；快照即"该时刻 subreddit 的样子"，不是实时内容。
- 本次实际打开的快照共 5 个：2026-08-07（33 帖）、2026-09-05（37 帖）、2026-10-02（28 帖）、2026-04-09（36 帖）、2026-02-21（44 帖，合计 178 帖）。
- **但只有 2026-08-07 这一个快照返回了全部 33 条帖子的标题与正文**；其余 4 个快照本次只读到其首帖全文。因此：
  - **主题聚类与频次统计仅基于 33 条可见标题**（标注为"可见样本 n=33"）；
  - 其余 4 个快照仅用于取逐字引文，**不计入频次**，避免虚报样本量。
- 镜像总览页可核事实：**169 Snapshot Moments、1819 Total Posts Captured**（URL 见 L-41）。
- 应用商店侧（iTunes Search API）：与生信相关的 3 条结果里，**有评分/评论的只有 1 条**（BioCyc：5.0 分、2 个评分），另两条评分数为 0 —— 说明"应用商店评论"这一路在生信领域本身数据稀薄。

### 5.2 主题聚类（可见样本 n=33）

| 主题 | 频次（帖） | 代表帖 |
|---|---|---|
| T1 方法/参数选择与"哪个工具才对" | 6 | scRNA 整合工具选型、UMAP 是否正常、染色质多组学整合、多重比对分类、假基因谱系、宿主去除 |
| T2 混杂与信号真实性（批次/解离/污染/归一化） | 5 | 解离签名、变异 call 膨胀、pseudobulk DE 用 raw 还是 decontX、ChIP-seq 归一化 |
| T3 可复现、代码共享、同行复核 | 5 | 湿实验室组无人复核代码、AI 生成代码是否被接受、代码是否公开、项目如何被清楚描述、项目反馈从哪来 |
| T4 工具可用性与环境安装 | 4 | jackhmmer 的 seqdb、AutoDock Vina 在 M2 Mac、Amber MD 上手、界面/UX 是否被当作正经方向 |
| T5 数据与资源可得性、许可与死链 | 4 | DrugBank 学术通道关闭、Lipase Engineering Database 死链、HPAP 找不到下载链接、合成数据是否该披露血缘 |
| T6 评估指标与统计严谨性 | 2 | 只报 Pareto/HV 单点值无方差、PLINK 今天还有用吗 |
| T7 AI 与自动化信任 | 3 | AI 代码会被看作 slop 吗、AlphaFold 预测的可信边界、每天用哪个 AI 平台 |
| T8 职业/行业生态与培训 | 4 | Biotecnica 课程是否靠谱、UX 是不是有名字的职业方向、教学、学术圈协作 |

### 5.3 逐字引文

**E-S5-01**（r/bioinformatics 快照 2026-08-07 09:08:12 UTC，u/farsight_vision；68 分 34 评论）
> “Is this something that happens frequently or no?”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-08-07T09%3A08%3A12.005153Z ｜抓取: 2026-12-19

**E-S5-02**（r/bioinformatics 快照 2026-09-05 12:36:47 UTC，snATAC 共识峰）
> “a personal heuristic being presented as a hard rule”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-09-05T12%3A36%3A47.150208Z ｜抓取: 2026-12-19

**E-S5-02b**（同帖）
> “Is filtering per-sample peaks by q-value”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-09-05T12%3A36%3A47.150208Z ｜抓取: 2026-12-19

**E-S5-03**（r/bioinformatics 快照 2026-08-07，u/Ok_Estate9834；11 分 22 评论）
> “Also are you even supposed to share your code?”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-08-07T09%3A08%3A12.005153Z ｜抓取: 2026-12-19

**E-S5-04**（r/bioinformatics 快照 2026-08-07，u/Butterscotch4058；36 分 23 评论）
> “the underlying science is already complex”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-08-07T09%3A08%3A12.005153Z ｜抓取: 2026-12-19

**E-S5-05**（r/bioinformatics 快照 2026-08-07，u/Euphoric-Plan-3638）
> “there are no confidence intervals”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-08-07T09%3A08%3A12.005153Z ｜抓取: 2026-12-19

**E-S5-06**（r/bioinformatics 快照 2026-08-07，u/R_Fr_L）
> “the impact will probably still be there”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-08-07T09%3A08%3A12.005153Z ｜抓取: 2026-12-19

**E-S5-07**（r/bioinformatics 快照 2026-08-07，u/_YumikA）
> “very uneven by cell type”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-08-07T09%3A08%3A12.005153Z ｜抓取: 2026-12-19

**E-S5-08**（r/bioinformatics 快照 2026-08-07，u/PrincipleDense5592）
> “seriously inflated with germline variants”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-08-07T09%3A08%3A12.005153Z ｜抓取: 2026-12-19

**E-S5-09**（r/bioinformatics 快照 2026-08-07，u/serotoninseesaw）
> “I'm trying to get the processed scRNA-seq object from HPAP”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-08-07T09%3A08%3A12.005153Z ｜抓取: 2026-12-19

**E-S5-10**（r/bioinformatics 快照 2026-08-07，u/revolutionarybear）
> “they've indefinitely paused all dataset downloads”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-08-07T09%3A08%3A12.005153Z ｜抓取: 2026-12-19

**E-S5-11**（r/bioinformatics 快照 2026-08-07，u/why_wyvern）
> “the same bioinformatics project can be described”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-08-07T09%3A08%3A12.005153Z ｜抓取: 2026-12-19

**E-S5-12**（r/bioinformatics 快照 2026-04-09 17:58:00 UTC）
> “Are AlphaFold predictions being used”
> URL: https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots/2026-04-09T17%3A58%3A00.654638Z ｜抓取: 2026-12-19

**E-S5-13**（iTunes Search API，term=bioinformatics）
> “"averageUserRating":5”
> URL: https://itunes.apple.com/search?term=bioinformatics&entity=software&limit=3 ｜抓取: 2026-12-19

---

## 6. 对 PLAN 的影响

> 以下保留原建议编号。任务映射和当前状态见 PLAN.md v2。

### 6.1 逐条影响（落到具体编号）

| # | PLAN 现有编号 | 调研结论 | v2 应做的改动 | 依据 |
|---|---|---|---|---|
| P-01 | **O2**（入口 B 原始数据流程） | 输入 schema 校验是行业默认（扩展名、样本名空白、字段完整性、链特异性） | **修改**：O2 的验收脚本 `tests/test_entry_b.py` 增加"输入 schema 校验器"用例：`.fastq.gz/.fq.gz` 扩展名、sample 名无空白、必填字段齐全、链特异性取值集合 | [E-S2-11] |
| P-02 | **O2** | 参考基因组/注释 ID 格式（gencode 的 `\|` 分隔）是高频翻车点 | **加入**：O2 增列「参考与注释版本登记 + transcript/gene ID 映射表」产物 | [E-S2-05] |
| P-03 | **O3**（公认实现替换自写） | 混合/混杂无法事后回归，必须在方法学里写明 | **加入**：O3 增列"混杂因素登记（批次/解离/ambient 污染）"，并在对照测试中给出"结论对参数/阈值的敏感性"用例 | [E-S5-06][E-S5-07][E-S5-05] |
| P-04 | **O3** | 审计类研究（部署性/可迁移性审计）本身是可交付物 | **加入**：O3 的 `docs/BENCHMARK_*.md` 增加一节「可迁移性审计」（本数据结论在另一公开数据集上是否成立） | [E-S3-06] |
| P-05 | **O4**（交付包顶层六件套） | 顶层还缺「交付物使用许可/数据使用许可」「失败与未通过项记录」「数据公开材料」 | **修改**：O4 的六件套扩充为九件套，新增 `LICENSE_AND_ACCESS.md`、`FAILED_AND_EXCLUDED.md`、`DEPOSITION_MATERIALS/`；证据文件改为 `tests/test_delivery_contract.py` 增加三类断言 | [E-S1-01b][E-S1-03][E-S3-06] |
| P-06 | **O4** | 方法学文字要逐分析给引用，并按社区通行章节结构组织 | **修改**：O4 的 `METHODS.md` 增加「章节结构 = Introduction / Materials-Methods / Benchmark / Biological Validation / Interpretation / Discussion」对齐，并逐分析列引用 | [E-S4-03][E-S4-03b] |
| P-07 | **O4** | 交付包应自我说明"从原始数据到结果的完整历史" | **加入**：O4 增 `provenance/`（原始数据清单、每步输入输出哈希、处理事件流水），对应 FAIR R1.2 与 Romics_object 式自包含制品 | [E-S1-01][E-S1-01c][E-S3-01b] |
| P-08 | **O4** | 图/表要能直接进论文 | **修改**：O4 的图输出规格增列「期刊版式清单」（字号/线宽/配色可辨/300dpi PNG + 矢量 PDF + 中英 caption），并把 `result_tree.html` 与 `Report/index.html` 做到"客户点开即懂" | [E-S2-12][E-S1-04] |
| P-09 | **O4** | QC 汇总本身在大规模项目上会超时，必须有预算与降级策略 | **修改**：O4/O6 的 `docs/PERFORMANCE_BUDGET.md` 增加 MultiQC 阶段的时间/内存上限与分片降级方案 | [E-S2-09] |
| P-10 | **O9a**（每层 README 六段） | 校验器要同时校验"清单与实际一致"和"六段非空" | **修改**：`tests/test_readme_contract.py` 明确六段判定规则（标题可识别 + 非空 + 文件清单逐项可在磁盘命中 + 局限段不得为占位） | [E-S2-12] |
| P-11 | **O11**（order run 全自动） | 客户要的还有"数据可公开"这一步 | **加入**：O11 的交付物清单增加 accession 预留（GEO/SRA 提交准备包），人类数据须带知情同意确认项 | [E-S1-03][E-S1-03b] |
| P-12 | **O11** | 产物目录集中定义，避免参数散落传播出错 | **修改**：O11 用 nextflow 的 workflow output DSL 取代散落的 publishDir，集中定义交付目录 | [E-S2-13][E-S2-06] |
| P-13 | **O7**（每模态 3 客户演练） | 客户演练要覆盖"在独立公开数据集上复跑"（外部验证） | **修改**：`scripts/client_drill.py` 增加"跨数据集复跑"演练项；`docs/CLIENT_DRILL_REVIEW.md` 增加"独立验证覆盖率" | [E-S3-05] |
| P-14 | **G-SEC** | MultiQC 是 GPL-3.0，MetaboAnalystR/MicrobiomeAnalystR/iDEP 许可证未判定 | **修改**：`docs/LICENSE_DECISIONS.md` 增三条：MultiQC 只分发其产出不改源码；MetaboAnalystR / MicrobiomeAnalystR / iDEP 的 SPDX 状态（NOASSERTION / null）需人工核对后落笔 | [L-10][L-19][L-20][L-18] |
| P-15 | **G-BORROW** | 借用台账需覆盖本次调研到的可借对象 | **修改**：`docs/BORROW_LEDGER.csv` 增列：Nextflow、nf-core/rnaseq、MultiQC、Snakemake、MetaboAnalystR、MicrobiomeAnalystR、iDEP、Hiplot、GTN、GA4GH、FRED、scFAIR | 附录 A |
| P-16 | **R1**（不用下位替代） | 已排除的替代候选要写进反偷工说明 | **修改**：R1 增列「已排除候选与排除理由」，与 M-01…M-04 的排除清单对齐 | §3.4 |
| P-17 | **R7**（报告诚实） | 诚实要落到"失败/未通过项也要交付" | **加入**：R7 增列"交付物必须包含 FAILED_AND_EXCLUDED.md，不得隐去失败步骤" | [E-S3-06] |
| P-18 | **M0**（调研与设计出口） | 本调研未过 G-RESEARCH 全闸门（见附录 C） | **加入**：M0 出口条件里明确列出 G-RESEARCH 的通过判据与当前差距，不允许默认通过 | 附录 C |
| P-19 | **PLAN 版本** | 规范要求调研完成后 PLAN 升 v2 | **修改**：`omicsflow/PLAN.md` 版本号 v1.0 → v2.0，变更记录引用本 DOSSIER 的 P-01…P-18 | 11 号规范 §6 |
| P-20 | **新增章节** | 本调研建议 PLAN 补一节「交付目录标准」 | **加入**：PLAN 新增章节，内容为 D-01…D-09 的借用决策 + O4 九件套 + O9a 六段 + `provenance/` + `DEPOSITION_MATERIALS/` | §3.1/§3.2 |

### 6.2 里程碑影响

| 里程碑 | 本调研带来的变化 |
|---|---|
| M0 调研与设计 | 追加 P-01…P-20；新增「交付目录标准」章节；G-RESEARCH 差距登记 |
| M1 核心功能 | O4 顶层由六件套扩为九件套；O9a 校验规则细化 |
| M2 全量当量 | O2 增输入 schema 校验器与参考/注释登记；O3 增混杂登记与敏感性用例 |
| M3 加固与红队 | O7 增跨数据集复跑演练；O4 QC 汇总加预算与降级；R7 增失败项交付 |
| M4 验收与盲评 | G-SEC 增三条许可证决策；G-BORROW 台账扩充；G-TRACE 覆盖新增交付物 |

---

## 7. 未解问题

| # | 问题 | 为什么现在答不了 | 怎么解（下一步） |
|---|---|---|---|
| U-01 | **诺禾级交付目录的准确清单**是什么（逐目录、逐文件） | 诺禾/华大/百迈客/美吉/迈维/联川/欧易/基迪奥/派森诺的**结果展示/样例报告页本次基本没打开**（见附录 B），无法据实抄录目录结构 | 换用可打开的镜像或人工访问各站「样例报告」页；补采后写 `docs/NOUVOGE_DIR_SPEC.md` |
| U-02 | **每个模态的"行业默认分析项"权威清单** | GTN 给出教程**分类计数**（如 Single Cell 43、Metabolomics 10），但未打开任一教程正文，无法据此断定"默认项" | 打开 GTN 各分类教程列表页，逐条打开教程核对其实际步骤，形成 `docs/MODAL_DEFAULTS.md` |
| U-03 | **RO-Crate 是否可直接满足"每层 README 六段 + 客户说明"** | 规范正文本次返回 `Not Found`（L-07），未读到 | 打开 w3id.org/ro/crate 正确版本页；补采后判断 M-04 的排除理由是否仍成立 |
| U-04 | **MultiQC 的 GPL-3.0 对交付分发到底有没有传染性风险** | 未取得法律结论；只核到 SPDX 标签 | 交付只放 MultiQC 产出文件（不改源码、不静态链接）；请法务确认边界 |
| U-05 | **MetaboAnalystR / MicrobiomeAnalystR / iDEP 的真实许可证** | GitHub API 显示 `NOASSERTION` / `null`，仓库页本次未打开 | 打开各仓库 LICENSE 文件原文抄录，落进 `docs/LICENSE_DECISIONS.md` |
| U-06 | **"客户最在意什么"的真实排序** | 用户声音来自 r/bioinformatics（研究者视角），**不是**付费客户视角；知乎/小红书/淘宝闲鱼本次不可达 | 补采电商与社媒评价；或用 O7 客户演练问卷直接测（更可靠） |
| U-07 | **多组学整合的默认参数与对照阈值** | Europe PMC 只给了检索命中数与题录，未打开基准论文全文 | 打开 L-40 的具体基准论文全文，抄方法学默认值 |
| U-08 | **空间转录组交付要出哪些图** | 只打开了 Genes 空间组学综述题录，未读正文；且 PLAN 的 O2 只写了"Space Ranger 输出+图像" | 打开该综述正文 + Space Ranger 官方输出清单，落到 O2 空间模态图清单 |
| U-09 | **16S 的数据库/分类器与树构建默认项** | PLAN 已列 cutadapt/DADA2/SILVA/树，但未核 SILVA 版本与分类器是否可商用可公开 | 打开 SILVA 许可页 + QIIME2 文档，补 `docs/LICENSE_DECISIONS.md` |
| U-10 | **审稿人质疑的量化频次** | 现有审稿人证据仅 1 个会议评审帖 + 若干文献推论，无频次统计 | 检索更多 arXiv/Europe PMC 的 review-response 类论文；或用 O7 独立评审的逐条打分代替频次 |
| U-11 | **交付包是否需要 RO-Crate/JSON-LD 元数据**才能被审稿人/平台接受** | 取决于目标期刊与数据平台政策，本次未核具体期刊要求 | 逐个目标期刊的 author guidelines 采样核对 |
| U-12 | **引文逐字存在率 100% 的核查** | agent-crosscheck 引文核查器本次**未运行**（无该工具的调用授权记录） | 交由 agent-crosscheck 核查器按 11 号规范 §4 执行，输出为证 |

---

## 附录 A　初稿访问记录（50 行，含失败页和检索入口，不用于计数）

| # | URL | 类 | 结果 |
|---|---|---|---|
| A-01 | https://api.github.com/repos/nextflow-io/nextflow | S2 | OK |
| A-02 | https://api.github.com/repos/nf-core/rnaseq | S2 | OK |
| A-03 | https://api.github.com/repos/MultiQC/MultiQC | S2 | OK |
| A-04 | https://api.github.com/repos/Bioconductor/workflows | S2 | OK |
| A-05 | https://api.github.com/search/repositories?q=awesome+single+cell | S2 | OK |
| A-06 | https://api.github.com/search/repositories?q=snakemake+workflow | S2 | OK |
| A-07 | https://api.github.com/search/repositories?q=MetaboAnalyst+OR+MicrobiomeAnalyst | S2 | OK |
| A-08 | https://api.github.com/search/repositories?q=Hiplot+OR+ImageGP+OR+BioLadder+OR+iDEP | S2 | OK |
| A-09 | https://api.github.com/search/issues?q=repo:nf-core/rnaseq+label:bug+comments:>5 | S2 | OK（total_count 61） |
| A-10 | https://api.github.com/repos/nextflow-io/nextflow/issues?state=all&per_page=10&sort=comments | S2 | OK |
| A-11 | https://api.github.com/repos/nf-core/rnaseq/issues?state=all&per_page=10&sort=comments | S2 | OK |
| A-12 | https://training.galaxyproject.org/ | S1 | OK |
| A-13 | https://usegalaxy.org/ | S1 | OK |
| A-14 | https://www.gofair.foundation/（经 https://www.go-fair.org/fair-principles/ 跳转） | S1 | OK |
| A-15 | https://www.ga4gh.org/ | S1 | OK |
| A-16 | https://www.ncbi.nlm.nih.gov/sra/docs/submit/ | S1 | OK |
| A-17 | https://www.ebi.ac.uk/europepmc/.../search?query="batch effects" AND "single-cell" | S3 | OK（hitCount 24,339） |
| A-18 | https://www.ebi.ac.uk/europepmc/.../search?query="computational reproducibility" AND "omics" | S3 | OK（hitCount 184） |
| A-19 | https://www.ebi.ac.uk/europepmc/.../search?query="microbiome analysis workflow" AND "best practices" | S3 | OK（hitCount 5） |
| A-20 | https://www.ebi.ac.uk/europepmc/.../search?query="alpha diversity" AND "pitfalls" | S3 | OK（hitCount 359） |
| A-21 | https://www.ebi.ac.uk/europepmc/.../search?query="MIAME" AND "MINSEQE" | S3 | OK（hitCount 116） |
| A-22 | https://www.ebi.ac.uk/europepmc/.../search?query="single-cell" AND "benchmark" AND "integration" AND "review" | S3 | OK（hitCount 7,365） |
| A-23 | https://www.ebi.ac.uk/europepmc/.../search?query="reproducib" AND "single-cell" AND "reviewer" | S3 | OK（hitCount 0） |
| A-24 | https://reddit.sentinel-team.org/subreddits/bioinformatics/snapshots | S4/S5 | OK（169 快照 / 1,819 帖） |
| A-25 | .../snapshots/2026-08-07T09:08:12.005153Z | S4/S5 | OK（33 帖全标题） |
| A-26 | .../snapshots/2026-09-05T12:36:47.150208Z | S4/S5 | OK（首帖全文） |
| A-27 | .../snapshots/2026-10-02T22:00:34.337282Z | S4/S5 | OK（首帖全文） |
| A-28 | .../snapshots/2026-04-09T17:58:00.654638Z | S4/S5 | OK（首帖全文） |
| A-29 | .../snapshots/2026-02-21T03:44:21.558745Z | S4/S5 | OK（首帖全文） |
| A-30 | .../snapshots/2026-03-04T15:01:46.811729Z | S4/S5 | 打开但内容为空（"Failed to load snapshot"） |
| A-31 | https://itunes.apple.com/search?term=bioinformatics&entity=software&limit=3 | S5 | OK（resultCount 3） |
| A-32 | https://api.github.com/repos/openbiox/imageGP | S2 | 404（见附录 B） |
| A-33 | https://api.github.com/repos/chenyong2github/BioLadder | S2 | 404 |
| A-34 | https://api.github.com/repos/xiaoyang-liu/Hiplot | S2 | 404（真实仓库为 facebookresearch/hiplot，已用 A-08 取得） |
| A-35 | https://api.github.com/repos/BioinformaticsFMRP/Elixir | S2 | 404 |
| A-36 | https://api.github.com/repos/LSEQINC/idep | S2 | 404（真实为 iDEP-SDSU/idep，已用 A-08 取得） |
| A-37 | https://api.github.com/repos/YosefLab/awesome-single-cell | S2 | 404（真实为 seandavi/awesome-single-cell） |
| A-38 | https://api.github.com/repos/omnidev/awesome-multi-omics | S2 | 404 |
| A-39 | https://api.github.com/repos/ropensci/awesome-bioinformatics | S2 | 404 |
| A-40 | https://api.github.com/repos/snakemake/snakemake-workflows | S2 | 404 |
| A-41 | https://api.github.com/search/repositories?q=topic:omics+OR+topic:bioinformatics+stars:>500 | S2 | 422（查询写法不被 GitHub 搜索接受） |
| A-42 | https://www.metabolomicsstandards.org/ | S1 | 网络请求失败 |
| A-43 | https://www.ncbi.nlm.nih.gov/geo/info/miame | S1 | 反爬验证页（未读到正文） |
| A-44 | https://www.bioinformatics.cn/ | S4 | 打开但内容为**域名售卖页**（"您正在访问的域名可以转让出售"），非生信技能树站点 |
| A-45 | https://www.biostars.org/ | S4 | Cloudflare 挑战页（"Just a moment..."） |
| A-46 | https://www.seqanswers.com/ | S4 | Cloudflare 挑战页（"正在进行安全验证"） |
| A-47 | https://www.zhihu.com/search?q=生信外包+返工 | S5 | 反爬脚本页，无内容 |
| A-48 | https://w3id.org/ro/crate/1.1/ | S1 | `Not Found` |
| A-49 | https://snakemake-workflows.readthedocs.io/en/latest/ | S2 | 404（Documentation page not found） |
| A-50 | https://www.novogene.com/cn/services/ | S1 | 站点致命错误页（"此站点遇到了致命错误"） |

---

## 附录 B　UNREACHABLE / 未打开清单（不凭记忆补写）

| 目标 | URL | 状态 |
|---|---|---|
| 诺禾服务页 | https://www.novogene.com/cn/services/ | UNREACHABLE（WordPress 致命错误） |
| 诺禾/华大/百迈客/美吉/迈维/联川/欧易/基迪奥/派森诺 结果展示 / 样例报告 / 技术白皮书 | 各自官网（本次未取得可访问 URL） | **未打开**（U-01 的核心缺口） |
| Metabolomics Standards Initiative | https://www.metabolomicsstandards.org/ | UNREACHABLE（网络请求失败） |
| NCBI GEO MIAME 页 | https://www.ncbi.nlm.nih.gov/geo/info/miame | UNREACHABLE（浏览器验证） |
| RO-Crate 1.1 规范 | https://w3id.org/ro/crate/1.1/ | UNREACHABLE（Not Found） |
| Biostars | https://www.biostars.org/ | UNREACHABLE（Cloudflare） |
| SEQanswers | https://www.seqanswers.com/ | UNREACHABLE（Cloudflare） |
| 生信技能树 | https://www.bioinformatics.cn/ | 页面存在但已是**域名售卖页**，原站不可用 |
| 知乎「生信外包 返工」搜索 | https://www.zhihu.com/search?q=生信外包+返工 | UNREACHABLE（反爬） |
| 小红书 / 微博 / B站 / 淘宝 / 闲鱼 生信分析服务评价 | — | **未打开**（需登录态或反爬，本次未尝试） |
| Google Play 应用评价 | — | **未打开**（未尝试） |
| 27 个 GitHub 仓库路径（Hiplot/BioLadder/iDEP/awesome 系列等，见 A-32…A-40） | — | UNREACHABLE（404） |
| Snakemake workflow catalog 文档 | https://snakemake-workflows.readthedocs.io/en/latest/ | UNREACHABLE（404） |
| MultiQC 官方文档 | https://docs.multiqc.io/ | UNREACHABLE（前序会话已实测 network request failed，本次未重试） |
| reddit.com 主站 | https://reddit.com | UNREACHABLE（网络安全拦截），改用镜像 |
| pypi / npm 包下载量 | — | **未采集**（故台账"成熟度"只用星标/推送日/评分，未写下载量） |
| GTN 各分类教程正文 | https://training.galaxyproject.org/ | 仅首页计数可见，**教程正文未打开**（U-02） |

---


## 附录 C　复核口径

- 只计 §4–5 逐字核验命中的独立 URL 和 §2.6 已读取原始记录的仓库。附录 A 不累加，§2.7 不参与下限。S4 与 S5 共用网址时只计一次。详见 QUOTE_AUDIT.json。
- GitHub 改用各 issue/PR 正文。Europe PMC 按文献 ID 限定唯一结果，仅查标题和摘要。Galaxy 核对 description。S5-09、S5-12 原来拼接了不连续的片段，现只保留原文连续部分。其余超过 60 字符的引文也已缩短。U-03 已补查，U-12 完成本地核对，独立复核另计。
- §5.2 仍用初稿的 33 条标题样本，频次只描述该样本。复核时 Chrome 实际加载了五个快照，未扩大统计样本。§3 保留四类决策、15 条盲区及四项自研的排除理由。
- 复跑时从仓库根运行 `node scripts/research_browser.cjs && python3 scripts/verify_dossier.py --refresh`。原始正文只留在本地缓存。新抓取失败需复核，不能据此指控引文造假。独立评审与正式核查器回执未取得前，G-RESEARCH 保持未通过。
