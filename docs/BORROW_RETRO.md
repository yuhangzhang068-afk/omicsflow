# 借用优先复盘（S5 · E-Borrow；V2 Epic J4 复核 2026-12-19）

> 日期：2026-12-18（S5）· V2 借用复核：2026-12-19 · 规则：`_briefs/02_BORROW_FIRST_HARD_RULES.md` · 验证命令：`make check`（含 `scripts/borrow_check.py --profile full`）。

## 1. 硬指标数字表（`borrow_check.py --profile full` 实测，2026-12-19 V2 复核后）

| 指标 | 达标线（产品级） | 实测 | 证据 |
|---|---:|---:|---|
| 调研（seen，去重台账行） | ≥60 | **139** | `docs/BORROW_LEDGER.csv`（新增 124–139 共 16 行，更新 13 行） |
| 深评（deep：许可证+最近提交） | ≥20 | **139** | 同上；GitHub API/Bioconductor/CRAN/本地包实查，`last_commit` 为仓库 pushed_at/包日期/发布日；Hiplot 无公开 commit 记 2026-12-19 查证日 |
| 下载并冒烟（smoke：日志真实存在非空） | ≥15 | **60** | `logs/borrow/*.txt`（2026-12-19 新增 11 份真实运行/缓存校验日志；含 exit_code 与耗时） |
| 采用（adopt：集成路径+依赖清单命中） | — | **61** | 依赖清单/集成文件含名称；GPL/AGPL/LGPL 均 call |
| 承重采用（load_bearing 含 base） | ≥10 | **29** | 台账 `removal_effect` 逐项写明移除会坏什么（base 7 + load_bearing 22） |
| 架构底座（base） | ≥3 | **7** | FastAPI、Jinja2、pandas、NumPy、PyDESeq2、scanpy、squidpy |
| Skill / MCP / CLI 智能体工具（skill_mcp） | ≥2 | **2** | pip-audit（依赖漏洞审计 CLI）、playwright-core（浏览器自动化 E2E/截图） |
| 删除的自写代码行数 | 越多越好 | **11 行删除（净 -4 行，1 项替换）** | S4：`metabolomics.benjamini_hochberg` 旧实现 → `scipy.stats.false_discovery_control(method="bh")`；`git diff --numstat` 7+/11-；测试 12+8 通过 |

补充：台账 139 条中 adopt 61 / defer 40 / reject 38；采用角色 base 7、load_bearing 22、utility 15、reference 15、skill_mcp 2。`borrow_check` 退出码 0；警告项均已在台账 notes 写明理由（Artistic-2.0 非白名单人工确认：ANCOMBC/clusterProfiler/GSVA/spatialLIBD；超过 24 个月仍采用：scrublet/SingleR/celldex/STRING v12.0）。

## 2. S0–S5 执行记录

- **S0 架构借用审计**：`docs/ARCHITECTURE_BORROW_AUDIT.md`；生产自写 25,927 非空行（L0 2,643 / L1 2,606 / L2 11,696 / L3 11,982）+ 测试 5,573；列出全部自写 L0–L2 与替换优先级。
- **S1 调研**：123 项候选；按 `gh api repos/{owner}/{repo}` 实时取 stars/pushed_at/license（缓存 `.cache/borrow/gh_meta.json`，不入库）；Bioconductor 包用包 DESCRIPTION + `git clone --depth 1` 日期校验；未核实项标注“以仓库为准”并拒绝/暂缓。
- **S2 下载与冒烟**：49 份 `logs/borrow/<name>.txt`；Python 包在 `.venv`/`.venv-sc` 真实运行最小示例；R 包用 `Rscript --vanilla` load+版本（vegan 跑 `dune` 距离）；前端 `vite --version`/`tsc --version`/playwright 路径；pip-audit 实跑 `2.10.1`；agent-crosscheck `python -m crosscheck --help`；scikit-bio/pandera 等未安装候选只做元数据深评。
- **S3 融合架构**：`docs/FUSION_ARCHITECTURE.md`（底座/引擎/自写边界/同类唯一/风险）。
- **S4 迁移与融合**：已落地 BH FDR 替换（独立文件改动，见下）；其余自写 L0–L2 逐项写入 `docs/OWN_CODE_JUSTIFICATION.md`（每项 ≥5 候选及原因）；台账 `replaces_own_module` 标出历史已替换项（PyDESeq2/scanpy/squidpy/R 包/agent-crosscheck 等）。
- **S5 复盘**：本文；`docs/PATCHES.md` 记录无上游补丁。

## 3. 踩坑、拒绝与仍自写

### 3.1 踩坑
1. `gh api` 查到的部分 R 包仓库名已迁移（remotezip/ANCOMBC/celldex/muscat/ropls），首次 404；按 `gh search repos` 纠正并清理缓存重查。
2. GitHub `pushed_at` 不等于“最后一次 commit”；对 edgeR/limma 改用 Bioconductor `git clone --depth 1` 取真实 commit 日期；台账 notes 标注 `GitHub pushed=`。
3. 许可证不能只看 README：`Maaslin2` 实为 MIT，`phyloseq` 实为 AGPL-3，`DESeq2` 为 LGPL-3，`ropls` 为 CeCILL；以仓库 API/包 DESCRIPTION 为准并修正台账。
4. `scrublet` 0.2.3 对小矩阵/高维过滤会抛 `n_components`/非齐次阈值错误；改用 300×150 最小示例并走 `scanpy.scrublet` 后端验证通过（与 scrna 管线一致）。
5. 冒烟日志的 `cmd` 曾包含本机绝对路径；已统一改写为相对路径/占位符并全量重写日志，`precommit_check` 校验无绝对 home 路径。
6. `matplotlib` 的 SPDX 为 PSF-2.0（GitHub API 返回空）；在台账显式写入并加入版本说明。

### 3.2 主要拒绝/暂缓件
- **服务型/重依赖**：Celery/RQ/Huey/Dramatiq/Arq（需 broker）；MLflow/DVC/Datasette/Vitessce/cellxgene（需服务或大运行时）；GROBID/Docling/PyMuPDF（不处理 PDF 或 AGPL 嵌入）。
- **竞争底座（同类只选一）**：D3、Observable Plot、Vega-Lite、Apache ECharts（与 Plotly.js 冲突）；Radix/React Aria/Ark/TanStack Table/cmdk（React 生态与原生 TS 冲突）；Seurat（与 scanpy 双引擎）。
- **GPL/AGPL 嵌入限制**：PyMuPDF（AGPL）、eLabFTW（AGPL 网络服务）拒绝；vegan/ALDEx2/ANCOMBC/phyloseq/scran/SingleR/BayesSpace/muscat/ropls 仅 call；V2 新增 decoupleR（GPL-3）、WGCNA（GPL-2/3）、MOFA2（LGPL-3）、mixOmics（DESCRIPTION GPL-2+ / 仓库 AGPL-3）同样只 call/reference。
- **业务/离线不匹配**：pandera/frictionless/GE/csvkit（保留自定义错误分级）；scvi-tools/celltypist/decoupler/pertpy/scCODA/muon（体量/模型权重/预登记外）；Snakemake/Nextflow/QIIME2/PICRUSt2/LEfSe/xcms/MetaboAnalystR（环境/依赖/未在预登记）；Vitessce/igv.js/Quarto/Jupyter Book（离线静态交付不匹配）。V2 中 mixOmics 仅作可选 DIABLO 参考与 nutrimouse 导出（call），MOFA2 仅装未运行，见 §5。
- **超过 24 个月无提交仍采用**：scrublet（0.2.3，稳定小包，已锁定且 T7 scrublet 流程使用）、SingleR/celldex（Bioconductor 2024 包，注释参考；功能稳定；gate 依赖）——理由写入台账 notes，接受警告。

### 3.3 仍自写及理由
见 `docs/OWN_CODE_JUSTIFICATION.md`：Web 薄队列（无 broker 单机）、16S/代谢组预登记统计补位、跨表校验、确定性交付存储、声明抽取适配、scRNA 比例/marker 面板、空间编排、CLI argparse 胶水、报告/图版 L3 版式与 gate 夹具。S4 下一替换：16S → scikit-bio（需重跑 gate 当量）、验证 → pandera、归档 → ro-crate-py。

## 4. 红队抽查准备

`scripts/borrow_check.py` 会验证采用的名称出现在依赖清单或集成文件；随机抽查 5 个采用项可核对：
- `scanpy` → `omicsflow/scrna/preprocess.py`（`sc.pp.*`），移除则 scRNA 流程与 gate 失败；
- `pydeseq2` → `omicsflow/engine_pydeseq2.py`（`DeseqDataSet`/`DeseqStats`）；
- `squidpy` → `omicsflow/spatial/pipeline.py`；
- `agent-crosscheck` → `omicsflow/crosscheck.py` 子进程 `python -m crosscheck`，六模态 267/267；
- `fastapi` → `omicsflow/web/app.py`，Web 无法启动。
- V2 新增可抽查：`WGCNA` → `scripts/figures/rnaseq_wgcna.R`（8.WGCNA 目录缺失）；`GSVA`/`decoupleR` → `scripts/references/pathway_activity_ref.R`、`tf_activity_ref.R`（缺失回退 base R）；`STRING`/`CollecTRI` → `omicsflow/rnaseq_enrichment_deep.py`、`rnaseq_tf_activity.py`（缓存不入库，缺失降级）。

## 5. V2 Epic J4 借用复核（2026-12-19）

### 5.1 本轮新增/更新与分类统计

- **新增 16 行（124–139）**：GSVA（adopt）、decoupleR（adopt）、WGCNA（adopt）、STRING（adopt，CC-BY-4.0 本地缓存）、CollecTRI（adopt，research-use 本地缓存）、MOFA2（defer）、ComplexHeatmap（defer）、ClusterGVis（defer）、microeco（defer）、lefser（defer）、nf-core/ampliseq（defer）、airway (GSE52778)（defer）、ggClusterNet（reject）、iDEP（reject）、Hiplot（reject）、ImageGP（reject）。
- **更新 13 行**：fgsea（defer→adopt，R 快路径 GSEA 参考）、clusterProfiler（defer→adopt，R ORA 参考）、mixOmics（defer→adopt，可选 R DIABLO/PLS-DA/数据导出参考）、vegan、ANCOMBC、Maaslin2、phyloseq、MultiQC、Quarto、decoupler (Python)（保留 defer 并改名避免与 R decoupleR 重名）、PICRUSt2、LEfSe、MetaboAnalystR。
- **统计**：台账 139 行 = adopt 61 / defer 40 / reject 38；采用角色 base 7 / load_bearing 22 / utility 15 / reference 15 / skill_mcp 2；深评 139、冒烟 60。新增真实冒烟日志 11 份：`fgsea`、`clusterprofiler`、`gsva`、`decoupler`、`wgcna`、`mixomics`、`collectri`、`string`、`airway`、`mofa2`、`complexheatmap`。

### 5.2 实际采用与融合边界（V2）

- **RNA-seq 深度富集**：主实现仍为 gseapy 离线 GMT + Python 超几何；fgsea（`fgseaMultilevel`）与 clusterProfiler（`enricher`）通过独立 `Rscript` 作为数值对照参考，不拷源码；KEGG 不内置、不自动下载。
- **WGCNA**：8.WGCNA 主计算由 `scripts/figures/rnaseq_wgcna.R` 调用 CRAN WGCNA 1.74 完成，`scripts/references/wgcna_ref.R` 用 base R SVD + WGCNA adjacency 独立复核；GPL-2/3 仅外部 Rscript call，不嵌入。
- **通路/TF 活性**：Python 侧 gseapy ssGSEA 与 SciPy ULM 为主；GSVA 2.6.15、decoupleR 2.17.0 只在 `.cache/Rlib` 可选加载，缺失时回退 base R 公式；两者不入库、不随仓库分发。
- **多组学**：Python sklearn/SVD/PLS 为主；mixOmics 6.36.0 仅作可选 DIABLO 对照与 nutrimouse 导出（独立 Rscript call）；MOFA2 1.22.1 仅安装检查（`package_installed_backend_not_run`），未运行后端。
- **先验数据缓存**：CollecTRI（OmniPath human 62411 边 / mouse 39521 边）与 STRING v12.0 mouse（201860 边，combined_score>=700）只在 `.cache/`，未提交、不随交付包分发；缺失时 TF 活性族跳过、PPI 退回本地共表达/通路回退并如实标注“非 STRING”。
- **公开自测数据**：airway 1.32.0 与 `.cache/public_airway`（63677×10）仅本机自测/参考，未入库；`datasets/gate_registry.json` 仍列 deferred/pending_approval，未纳入默认 gate。

### 5.3 候选、拒绝与许可证陷阱

- **defer 候选**：MOFA2（LGPL-3，仅装未跑）、ComplexHeatmap（MIT，已装未调用，当前热图用 pheatmap/omicsflow_plate）、ClusterGVis（MIT，未装，时序聚类图候选）、microeco（GPL-3，未装，16S 群落生态候选）、lefser（Artistic-2.0，未装，LEfSe 的现代 R 替代候选）、nf-core/ampliseq 3.2.0（MIT，需 Nextflow/Docker，本机未运行；输入已是 feature×sample 表）、airway/GSE52778（LGPL/GEO 条款未单独声明，仅自测网关之外）。
- **reject**：ggClusterNet（DESCRIPTION 许可证为占位符且无 LICENSE，许可不明）、iDEP（仓库无 LICENSE，Shiny Web 服务离线不匹配）、Hiplot（仅在线网站服务条款，无 OSS 许可）、ImageGP（在线平台为主，代码 MIT 但离线交付不匹配，仅版式参考）。
- **许可证更正**：ANCOMBC 实际为 Artistic-2.0（Bioconductor 3.23 与 DESCRIPTION 2.14.0 实查；原台账误记 BSD-3-Clause）。mixOmics 的 Bioconductor DESCRIPTION 为 GPL (>= 2)，GitHub 仓库 LICENSE 为 AGPL-3.0，两处不一致，按更保守的 AGPL/GPL 处理且仅 call。Artistic-2.0（ANCOMBC/clusterProfiler/GSVA/spatialLIBD/lefser）不在 `borrow_check` 白名单但属自由软件许可，人工确认可再分发/修改需保留声明，接受警告并在台账 notes 记录。Maaslin2 为 MIT + file LICENSE；fgsea 为 MIT + file LICENCE；Quarto 为 MIT（COPYING.md）；MetaboAnalystR 为 MIT（LICENSE.md）；MOFA2 为 LGPL-3.0（LICENSE 实查）；STRING 为 CC BY 4.0（含商业使用但须署名并注明改动）；CollecTRI 仓库代码 GPL-3.0、regulon 数据为 research-use；airway 包 LGPL、GEO 数据条款未单独声明。
- **默认关闭项边界**：KEGG（版权受限）不内置不自动下载；CIBERSORT 默认关闭不自动下载依赖；PICRUSt2（GPL-3，需独立 conda + GB 级数据库）默认关闭、仅作者批准后独立环境 call，商业发布前复核 GPL 义务。

### 5.4 离线策略与未验证项

- 运行时不联网：GMT/STRING/CollecTRI 均读本地缓存；缓存缺失时降级/跳过而非自动下载；`.cache/Rlib` 的 GSVA/decoupleR/MOFA2/airway 只在存在时启用；clean clone 默认不含这些缓存。
- 未验证/限制：Hiplot 无公开 commit，`last_commit=2026-12-19` 为在线查证日期，仅确认平台可访问；ImageGP 官网自动抓取返回 403，仅 GitHub 代码与 README 可核实；GEO GSE52778 的再分发条款未单独声明；CollecTRI 组成资源（pypath resources.json）的逐资源许可未逐条审计，商业使用/再分发前须复核；MOFA2 后端未运行；ClusterGVis/microeco/ggClusterNet/lefser/nf-core ampliseq/iDEP/Hiplot/ImageGP 未安装或仅在线核验，无本地冒烟；mixOmics 许可两处不一致。
- **后续动作**：① V2 脚本还调用 glmnet/randomForest/pROC/survival/ggplot2/pheatmap/jsonlite/dynamicTreeCut/networkx/umap-learn，其中 glmnet（GPL-2）、randomForest（GPL-2/3）、pROC（GPL-3）、survival（LGPL-2+）已核对 CRAN，下轮补入台账并仅 call；② 由作者决定 airway 是否从 deferred 转为正式 gate 数据；③ 若交付包需附带 CollecTRI/STRING 数据，先完成商业/再分发许可复核并保留署名；④ 评估 ComplexHeatmap/MOFA2 是否进入后续版本路线图。
