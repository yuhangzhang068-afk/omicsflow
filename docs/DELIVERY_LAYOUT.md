# 交付目录层级与诺禾标准模块对照（DELIVERY_LAYOUT）

> 评估对象：已通过 gate 的交付包（scrna/spatial 验收集交付包；旧 3 模态为 `demo_ready/` 下旧骨架交付包）。状态只写实测有证据的结果；`无` 或 `部分` 即未达到诺禾标准模块当量，不粉饰。

## 统一骨架（新模态 scrna / spatial）

```
<项目>_delivery/
├─ 00.ReadMe.html            交付说明、文件索引、如何打开、术语表
├─ 01.RawData/               输入清单与哈希
├─ 02.QC/ …                 按模态编号目录（见下表）
├─ 98.SupFile/               方法学、版本、crosscheck 主张包、engine_reference.json
├─ 99.Report/                report.html + methods_zh.md + methods_en.md + figures.html
└─ MD5.txt                   全文件 sha256（沿用 delivery 校验，文件名沿用既有约定）
```

- 每个编号目录都有中英双语 `README.md`。
- 旧版路径保留兼容别名：`0.SupFile → 98.SupFile`、`6.Report → 99.Report`，根目录保留 `report.html`。
- 三个旧模态（16S/RNA-seq/代谢组）**尚未**改写为统一编号骨架，旧交付路径保持不动以保证已通过 gate 的 4 个数据集不回归。

## 对照表

### scrna

| 模块 / 能力 | 状态 | 说明与证据 |
|---|---|---|
| 01.RawData 输入清单与哈希 | 有 | 输入与校验 |
| 02.QC | 有 | MAD 自适应阈值、线粒体/核糖体、双细胞 |
| 03.Normalization_HVG | 有 | log-norm + HVG |
| 04.Integration | 有 | Harmony 整合，有多样本时启用并报告混合度 |
| 05.DimReduction_Clustering | 有 | PCA/UMAP/t-SNE、Leiden 分辨率扫描 |
| 06.MarkerGenes | 有 | Wilcoxon marker、热图/点图/小提琴 |
| 07.CellAnnotation | 有 | 标志基因打分 + SingleR，含置信度与未注释 |
| 08.DifferentialExpression | 有 | 仅伪批量（pseudobulk）DESeq2 |
| 09.Composition | 有 | 比例描述/检验，样本不足仅描述 |
| 10.Enrichment | 有 | GSEA/GO（本机已有基因集） |
| 11.Trajectory | 有 | PAGA/拟时序（数据适合时，探索性） |
| 12.CellCellCommunication | 有 | 探索性，图注标明 |

### spatial

| 模块 / 能力 | 状态 | 说明与证据 |
|---|---|---|
| 01.RawData/02.QC | 有 | Visium spot 质控、组织内/外 spot、QC 图 |
| 03.Normalization | 有 | 标准化与 HVG |
| 04.Clustering_SpatialDomains | 有 | 表达聚类 + 空间平滑域聚类；DLPFC ARI 0.3547 对人工层标注，vs R BayesSpace ARI 0.3262 |
| 05.SpatiallyVariableGenes | 有 | Moran's I（FDR）；DLPFC top100 与 R 重叠 0.77 |
| 06.Neighborhood_CoOccurrence | 有 | squidpy 邻域富集与共现 |
| 07.Markers_Overlay | 有 | 标志基因空间叠加 + H&E 底图 |
| 08.LigandReceptor | 部分 | 探索性；gate 确定性模式下网络无关为 not_run，独立运行尝试 OmniPath |
| 09.Deconvolution | 部分 | 仅当提供单细胞参考时执行；无参考不做并写明 |

### 16S amplicon

| 模块 / 能力 | 状态 | 说明与证据 |
|---|---|---|
| 物种组成图（按组/逐样本） | 有 | A1/A2 + Python 组成图 |
| 物种丰度聚类热图 | 有 | A3 + genus_heatmap |
| Alpha 多样性 | 有 | Observed/Shannon/Simpson，A5 + Python 图 |
| 稀释曲线 | 无 | 路线图，未实现 |
| Beta 多样性 PCoA | 有 | Bray-Curtis/Jaccard/Aitchison，带 PERMANOVA 标注 |
| NMDS | 无 | 路线图，未实现 |
| UPGMA 聚类树 | 无 | 路线图，未实现 |
| 距离矩阵热图 | 无 | 路线图，未实现 |
| PERMANOVA / PERMDISP | 有 | 自写实现与 vegan 独立对照 |
| ANOSIM / MRPP | 无 | 路线图，未实现 |
| 差异丰度（多方法共识） | 有 | ANCOM-BC/MaAsLin2/LINDA/ALDEx2 四法共识；ALDEx2 方向已修正 |
| LEfSe | 无 | 路线图，未实现 |
| 随机森林（防泄漏 CV） | 无 | 路线图，未实现 |
| 韦恩图 | 无 | 路线图，未实现 |
| 进化树 / 层次聚类树 | 无 | 仅热图行聚类树，独立树图未实现 |
| 相关性分析 | 无 | 路线图，未实现 |
| 功能预测 PICRUSt2 | 无 | 路线图，未实现 |
| 诺禾式统一编号目录 / 00.ReadMe.html / MD5.txt | 无 | 旧 16S 仍为 0.SupFile/1.QC/2.Mapping/3.Quant/4.Differential/5.Enrichment/6.Report 旧骨架 |

### RNA-seq

| 模块 / 能力 | 状态 | 说明与证据 |
|---|---|---|
| QC（样本级） | 有 | 18 图含 QC 与报告 |
| 表达概况（PCA/样本相关/分布） | 有 | pca/sample_distance/sample_correlation/expression_distribution |
| 差异表达（DESeq2） | 有 | PyDESeq2，火山/MA/top 热图 |
| 富集（GSEA/GO 点图） | 部分 | GSEA bubble/曲线有；独立 GO 点图未单独出图 |
| 可选 Network | 无 | 路线图，未实现 |
| 诺禾式统一编号目录 / 00.ReadMe.html / MD5.txt | 无 | 旧 RNA-seq 仍为 0.SupFile…6.Report 旧骨架 |

### 代谢组

| 模块 / 能力 | 状态 | 说明与证据 |
|---|---|---|
| QC 样本 CV | 有 | qc_cv 图与表 |
| PCA | 有 | scores 图 |
| PLS-DA | 有 | scores 图；防泄漏 CV |
| OPLS-DA | 无 | 路线图，未实现 |
| 置换检验 | 有 | M3_plsda_permutation |
| 差异（火山/VIP/箱线） | 有 | M4/M5/M7 |
| 通路分析 | 部分 | --pathways 可选实现；独立通路图未纳入 manifest |
| 相关性分析 | 无 | 路线图，未实现 |
| 诺禾式统一编号目录 / 00.ReadMe.html / MD5.txt | 无 | 旧代谢组仍为旧骨架 |


## E3 补齐评估（2026-12-18，按客户价值排序）

> 约束：旧 3 模态 4 个 gate 交付包已通过验收，且跨产品 Provenio 的 `demo_ready` 契约期望固定图数（amplicon 18 / metabolomics 13 / rnaseq 15 / omt 2）。任何改变旧包图数/路径的补齐都必须与 gate 重跑、Provenio 契约更新同一提交完成，不能只改一端。

| 优先级 | 缺口条目 | 客户价值 | 本轮决定 | 原因 / 路线图 |
|---|---|---|---|---|
| P0 | 旧 3 模态统一编号目录 + `00.ReadMe.html` + `MD5.txt` | 高：客户期望诺禾式目录与离线浏览 | 延后（T9 首批） | 会改变已过 gate 的 4 个数据集交付路径与 crosscheck 路径，需一次性迁移并同步更新 Provenio `demo_ready` 期望；E1/E2 渲染器已就绪（`render_delivery_browser`），迁移可直接复用，旧路径保留兼容别名。 |
| P0 | 16S 稀释曲线 / NMDS / UPGMA / 距离矩阵热图 | 高：16S 报告缺失最常被问的 β 多样性可视化 | 延后（T9，随旧包重排） | 可由现有 rarefied/距离表 + matplotlib/scipy/sklearn（已装、MIT/BSD）绘制，但会增加图数 → 必须同步 gate 与 Provenio 期望；不以假图占位。 |
| P1 | 16S ANOSIM / MRPP | 中：β 多样性组间检验 | 延后（T9） | 可借用已装 R `vegan::anosim/mrpp`（GPL，仅 `Rscript` 调用）；需与 PERMANOVA 一起写入方法学/多重检验说明。 |
| P1 | 代谢组 OPLS-DA + 置换 | 中高：代谢组客户常点名要 | 延后（T9） | 本机 R `ropls` 可用（CeCILL，仅调用）；需固定预处理与置换报告模板，新增图数会改 13 图基线与 Provenio 期望。 |
| P1 | 代谢组相关性分析 | 中 | 延后（T9） | 现有 processed 矩阵即可出相关性热图（scipy/matplotlib），与 OPLS-DA 同批更新基线。 |
| P1 | RNA-seq 独立 GO 点图 | 中 | 延后（T9） | 现有 `5.Enrichment` 表已含 GO 列（若启用 GO 基因集），点图属展示层；同批更新 15 图基线。 |
| P2 | 16S LEfSe | 低（有多方法共识替代） | 不做 | 无可维护的 Python 实现；R 亦未安装；现有 ANCOM-BC/MaAsLin2/LINDA/ALDEx2 四法共识已覆盖。 |
| P2 | 16S 随机森林（防泄漏 CV） | 低 | 延后（T9 可选） | sklearn 可用，但小样本/高维下易过拟合，需嵌套 CV 与置换基线；排在可视化缺口之后。 |
| P2 | 16S 韦恩图 | 低 | 延后（T9 可选） | 多组交集图；可在 UPGMA/NMDS 之后补。 |
| P2 | RNA-seq Network | 低 | 不做 | 需要 WGCNA/TOM 等独立重算法与参数选择，超出本轮交付范围；路线图列入可选增值模块。 |
| P2 | 16S PICRUSt2 | 低（依赖外置环境） | 不做 | 需要独立 conda/bioconda 环境与参考数据库（GB 级），本机无 Docker/conda；在客户需求确认后单列部署。 |
| — | 空间去卷积 / 配体受体 | — | 维持现状 | 去卷积仅在提供单细胞参考时运行；配体受体为探索性（gate 确定性模式 `not_run`）。 |

**gate 当量**：本轮不改变 4 个旧数据集的交付路径、图数或预登记阈值；上表延后项在 T9 与 gate 重跑 + Provenio 契约更新同批落地，当前 `docs/DELIVERY_LAYOUT.md` 与 `omicsflow/web/compat.json` 的 32 / 4 / 17 计数保持不变且如实标注。

## 计数汇总

- **有**：32
- **部分**：4
- **无**：17

计数与 `omicsflow/web/compat.json`（网页「与诺禾对照」页数据源）一致。

## 未完成与原因

- 旧 3 模态的第二档模块（16S 稀释曲线/NMDS/UPGMA/距离热图/ANOSIM/MRPP/LEfSe/随机森林/韦恩/相关性/PICRUSt2；代谢组 OPLS-DA/相关性；RNA-seq 独立 GO 点图/Network）未实现：本轮优先级为先交付 scrna/spatial 两个新模态与 Web 工作台；不做假图占位。
- 旧 3 模态编号目录重排未做：会改变已通过 gate 的 4 个数据集的交付哈希与 crosscheck 路径，需单独一轮迁移并全量重跑 4 个 gate 后再切换，避免本轮回退。
- 16S 独立 CLI 输出仍是原始分析表（无图/无编号骨架）；只有 gate 打包的 `demo_ready/amplicon_dietswap` 含 18 张图。
- 空间去卷积仅在有单细胞参考时执行；本轮 DLPFC/mouse/simulated 均未提供参考，故未实际验证去卷积。


### E3-V2 更新（2026-12-19）

V2 已将上表 P0/P1 展示缺口落到交付包，且不伪造占位图（实际证据见 `docs/PARITY_LEDGER.md §11` 与各 gate/parity 输出）：

| 原条目 | V2 状态 | 落点与证据 |
|---|---|---|
| 旧 3 模态统一编号目录 + `00.ReadMe.html` + `MD5.txt` | 已落地 | rnaseq 交付保留 `0.SupFile/1.QC/.../9.Advanced`；amplicon 追加 `01.DataInfo`…`08.FunctionPrediction`；metabolomics 追加深度编号目录；全部含 `00.ReadMe.html` 与 `MD5.txt`（见 `.cache/gate_test_*` 实包与 parity 退出 0） |
| 16S 稀释曲线 / NMDS / UPGMA / 距离矩阵热图 | 已落地 | `amplicon_deep.py` 输出 rarefaction curve、NMDS、样本/特征 UPGMA、距离热图及对应表；`03/04/05` 层 |
| 16S ANOSIM / MRPP | 已落地 | `amplicon_deep.py` 的 `_anosim` / `_mrpp`（纯 Python 置换 + 表） |
| 代谢组 OPLS-DA + 置换、相关性分析 | 已落地 | `metabolomics_deep.py` OPLS-DA/置换、相关性热图/网络、K-means、ROC 等 |
| RNA-seq 独立 GO 点图/气泡图 | 已落地 | `rnaseq_enrichment_deep.py` ORA/GSEA 气泡图与条形图（GO CC/MF/BP、Reactome、WikiPathways、Hallmark） |
| P2 可选（16S LEfSe/随机森林/韦恩、RNA-seq Network、PICRUSt2） | 维持不做/条件降级 | LEfSe 无维护 Python 实现；随机森林/韦恩为可选增值；PICRUSt2 需外置环境；WGCNA 已由 rnaseq 深度模块覆盖；不冒充已验证 |
| 空间去卷积 / 配体受体 | 探索性/条件能力 | `spatial/deep.py` 提供离线 curated LR 与 marker 去卷积探索；完整 CellPhoneDB/cell2location 不作虚假宣称 |

`omicsflow/web/compat.json` 与 `docs/DELIVERY_LAYOUT.md` 的旧包计数保持如实标注；V2 新包文件/图/表计数以 `docs/PARITY_LEDGER.md §11` 为准。
