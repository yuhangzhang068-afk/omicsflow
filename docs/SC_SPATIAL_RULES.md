# T7 单细胞与空间转录组预登记验收规则

> 写入时间：2026-12-17（在任何 T7 单细胞/空间实现与公开数据运行之前）。
> 规则一旦写入不得为了让结果通过而下调；未达到证据要求的能力一律标 `[~]`，不得写成通过。

## 0. 适用范围与输入边界

- 模态名：`scrna`（单细胞转录组）、`spatial`（空间转录组）。
- 上游 FASTQ → 计数矩阵（CellRanger / STARsolo / nf-core）**不在本轮范围**：不承诺、不执行、不报价。
- 输入起点：10x `matrix.mtx(.gz)` + `features.tsv` + `barcodes.tsv`（或 10x h5）、`.h5ad`、`.loom`、Seurat `.rds`（R 读取）、Visium `outs/`（`filtered_feature_bc_matrix.h5` 或 matrix 目录 + `spatial/` 坐标/组织图像）、带 `obsm["spatial"]` 的 `.h5ad`。数据规模超预算时必须走 `--subsample`，并在报告写明抽样数与随机种子。
- 分析只陈述计算结果，**不得宣称生物学结论**；所有“探索性”分析（轨迹、细胞通讯、配体受体、去卷积）必须在图注、表名与报告中标注“探索性”。
- 客户真实数据与课题真实数据不读取、不传给任何模型；仅公开或合成数据可进入 gate 与缓存。

## 1. 公共验收四关（两个新模态都必须全部通过）

1. **独立参考实现对照**：Python 引擎 vs R 引擎（同一输入、同一关键参数），记录可比指标与偏差。
2. **已知真值数据**：模拟真值或人工标注公开数据，按下列预登记指标判定。
3. **crosscheck 数值核对**：每个模态新增独立主张包，至少 24 条主张，`REFUTED = 0`；`PARTIAL / NEEDS_REVIEW` 逐条如实列出。
4. **性能与内存预算**：单次运行耗时与峰值 RSS 在预算内；超预算必须写明原因与替代路径。

另：两次独立运行（固定随机种子）核心输出哈希一致，或写明浮点容差与实际最大差；`figures_manifest.json` 的图数达到交付当量，报告内嵌图数 = manifest 条数。

## 2. 单细胞（`scrna`）

### 2.1 必备流程

1. 读入与格式检查（支持 10x mtx/h5、h5ad；缺文件/缺列/空矩阵给可读错误码）。
2. 细胞与基因 QC：`nFeature`、`nCount`、线粒体比例、核糖体比例；**阈值用 MAD 自适应**（median ± 3×MAD，方向按指标定义；若 MAD=0 用 IQR/分位数回退并记录），阈值写入 `qc.json` 与报告，不硬编码。
3. 双细胞检测：优先 `scrublet`（Python，固定 seed）；R 对照用 `scDblFinder`。记录预测双细胞数/比例。
4. 标准化与 HVG：library-size 标准化 + `log1p` + HVG（默认 2000，Seurat v3 flavor 或 `seurat_v3`）；可选 analytic Pearson residuals（记录版本与参数）。
5. PCA（默认 30 个成分）→ 邻接图（kNN）→ UMAP / t-SNE。
6. Leiden 聚类：分辨率扫描 `0.2, 0.4, 0.6, 0.8, 1.0`，报告各分辨率簇数与稳定性（固定 seed 重复子采样 80% 的 ARI 中位数 / 簇数）。
7. 多样本时整合：**Harmony（必做，至少一种）**；`scVI` 可用则作为第二对照；报告整合前后批次混合度（见 §2.3），不得无条件整合。
8. Marker 基因：Wilcoxon rank-sum（`scanpy.tl.rank_genes_groups`），输出各簇 top 表、热图、点图、小提琴图。
9. 细胞注释：
   - ① 标志基因打分法（`scanpy.tl.score_genes` 或等价），输出每类得分、置信度；
   - ② 参考注释：优先 CellTypist（模型文件许可必须核实并登记）；不可用时用 SingleR 或内置的公开 PBMC marker 参考表，并在报告明确说明所用参考与局限。
   - 每个细胞类型写出依据与置信度；低置信度（< 0.60 或 margin < 0.05）标 `未注释`，**禁止硬注释**。
10. 组间差异表达：**有重复样本时只允许 pseudobulk**——按 `样本 × 细胞类型` 聚合原始计数，用 PyDESeq2 / R DESeq2 或 edgeR；**严禁把每个细胞当重复做 Wilcoxon 后宣称显著**。无重复样本时明确写“无生物重复，不做显著性检验，仅展示描述性 marker/差异排序”。
11. 细胞比例：有重复且每组 ≥3 时用 propellers/scCODA 或带样本随机效应的模型；每组 <3 时明确写“仅描述，不做检验”。
12. 富集：沿用本仓库已有 GSEA/GO（本地 GMT，人/小鼠按物种选择），仅使用本机已有基因集。
13. 第二档探索（仅在数据适合时运行，图注标“探索性”）：PAGA/拟时序（`scanpy.tl.paga`/`dpt`）；细胞通讯（LIANA/decoupler 可用时，否则不做并写 `[~]`）。

### 2.2 数据集与预登记标准

| 数据集 ID | 来源/许可（获取前核对） | 用途 | 预登记标准 |
|---|---|---|---|
| `sc_pbmc3k` | 10x Genomics PBMC 3k（CC-BY-4.0 或 scanpy 镜像；登记 URL/SHA256） | 真实数据与经典 marker 真值 | ① 可读矩阵细胞数 ≈ 2,700（2,638–2,700 或下载版本实际，记录原始/过滤后）；② 核心谱系 T/B/NK/单核/DC/血小板 marker（CD3E/CD8A/NKG7/MS4A1/CD14/FCGR3A/PPBP/FCER1A）在不同簇显著高表达且被注释到对应类型；③ 与公开人工注释/参考标签按细胞比例加权准确率 ≥ 0.85（口径：只统计有明确参考标签的细胞，未注释计错；在文件中写明）；④ 引擎对照 §2.4；⑤ 复现哈希一致；⑥ 预算内。 |
| `sc_pbmc_multi` | Kang 2018 IFN-β 刺激 PBMC（GSE96583；scvi-tools/pertpy 的 h5ad 或公开镜像；登记许可） | 多样本多条件、伪批量差异与整合 | ① 至少 2 个条件 × ≥3 样本；② Harmony 整合前后批次混合度（见 §2.3）改善 ≥ 0.10 或整合后 ≥ 0.65；③ 伪批量差异按 `样本 × 细胞类型` 聚合、每组生物重复 ≥3 才检验，报告实际样本数与显著基因数；④ 若用单细胞 Wilcoxon 只能作为描述性补充并明确标注；⑤ 复现哈希一致、预算内。 |
| `sc_simulated` | R `splatter`（GPL-3，仅本机独立调用，不拷代码）生成，固定 seed；脚本与真值表入库，矩阵放 `.cache/` | 已知真值：3–5 个细胞群、已知差异基因、已知批次效应 | ① 聚类 ARI ≥ 0.85；② 差异基因（FDR 5% 伪批量，按模拟设计可检出）召回 ≥ 0.80 且精确率 ≥ 0.80；③ 批次混合度：整合前 vs 整合后记录，整合后 ≥ 0.65 且不低于整合前；④ 复现哈希一致。 |

### 2.3 指标定义（冻结口径）

- **聚类 ARI**：`sklearn.metrics.adjusted_rand_score(true, pred)`（以预测簇标签与真值/人工标注细胞标签计算）。
- **注释加权准确率**：`sum(weight_i * correct_i) / sum(weight_i)`，按参考细胞类型细胞数加权；未注释细胞记为错误；同时报告宏平均（macro recall）作为辅助，不替代主指标。
- **批次混合度（batch mixing score）**：在整合后嵌入/kNN（k=15，仅用样本/批次标签）上，`1 - |batch silhouette|`（每细胞取所有批次标签的平均 silhouette 的绝对值后取负再加 1，范围 0–1，越大越混合）；同时报告主细胞类型与批次标签的 kNN 邻居批次多样性（iLISI 风格）作为辅助。
- **差异基因召回/精确率**：以模拟真值 DE 基因集合为金标准；显著定义 `padj < 0.05`；`recall = TP/(TP+FN)`，`precision = TP/(TP+FP)`；`TP` 要求显著且方向与真值一致；无显著基因时 precision 记 0 并写明。
- **HVG top-2000 重叠**：Python 与 R 分别取高变基因前 2000 的基因集合 Jaccard / 重叠比例（`|A∩B|/2000`）。
- **Marker Jaccard**：对每个共同注释的细胞类型，取 Python 与 R 各自 top-20 标志基因（按 Wilcoxon 排名/校正 p）计算 Jaccard；报告中位数与范围。

### 2.4 引擎对照（Python scanpy vs R SingleCellExperiment+scran 或 Seurat）

同一份矩阵、同一组高变/过滤参数、同一 seed 下：

| 指标 | 预登记阈值 |
|---|---|
| HVG top-2000 重叠比例 | ≥ 0.80 |
| 聚类 ARI（Python Leiden vs R 对应聚类） | ≥ 0.70 |
| 各细胞类型 top-20 marker Jaccard 中位数 | ≥ 0.50 |

不达标 → 如实写“偏差”并给出根因，**不调阈值**；gate 结果按“通过，含 N 项偏差”记录，若偏差影响主结论则判 FAIL。

### 2.5 性能与复现

- PBMC3k：单次 ≤ 120 s，峰值 RSS ≤ 4 GiB。
- 30,000 细胞量级：≤ 10 min，≤ 12 GiB；超预算须有 `--subsample` 路径并在报告说明抽样。
- 固定 seed 两次运行：核心表（`*.tsv`）、核心 JSON（`*.json`，剥离时间戳/路径字段后）与 PNG 哈希一致；若浮点差异，报告最大绝对差并预登记容差 `1e-8`。
- crosscheck 主张包至少 24 项：细胞数、过滤前后细胞数、簇数、各簇细胞数、top marker、显著 DE 数与方向、比例；`REFUTED = 0`。

### 2.6 依赖预登记（许可证核实后使用；GPL 仅独立调用）

Python：`scanpy`(BSD-3)、`anndata`(BSD-3)、`scrublet`(MIT)、`harmonypy`、`scvi-tools`(BSD-3，如可装)、`celltypist`(MIT，模型许可另核)、`decoupler`(BSD-3)、`pertpy`(BSD-3，如可装)、`leidenalg`(GPL-3，独立 pip 依赖须在 THIRD_PARTY 标注仅调用)、`igraph`(GPL-2/BSD 双许可，按 BSD 使用需核实版本)、`scikit-learn`(BSD-3)。
R（独立调用，不拷代码）：`SingleCellExperiment`、`scran`、`scater`、`scDblFinder`、`SingleR`+`celldex`、`muscat`、`splatter`。外部 R 包若不兼容当前 R 4.6 可记录不可用，并在报告中说明替代。
Python 环境：`.venv-sc`（uv，Python 3.12），锁文件 `requirements-sc.lock`；主包 extras `omicsflow[sc]`；不改动现有 `.venv` 的锁定版本。

## 3. 空间转录组（`spatial`）

### 3.1 范围与流程

- 本轮先支持 **10x Visium spot 级**（`outs/` 目录或带 `obsm["spatial"]` 的 h5ad）；再支持一类单分子分辨率公开小样本（MERFISH 或 Xenium h5ad）作为扩展；**Visium HD 与 Slide-seq 不在本轮**，写入客户一页纸路线图。
- 流程：读入与格式检查 → spot QC（总 UMI、基因数、线粒体比例、组织内/外 spot；Visium 图像存在时报告组织覆盖）→ 标准化（log1p，HVG）→ 降维与聚类（表达聚类 Leiden；空间感知聚类 Python 空间平滑/邻域加权 Leiden，并与 R BayesSpace 结果比较；预登记主结果采用空间感知聚类，表达聚类作为对照）→ 空间可变基因（`squidpy.gr.spatial_autocorr` Moran's I，FDR BH；记录基因集与过滤阈值）→ 邻域富集与共现（`nhood_enrichment`、`co_occurrence`）→ 簇 marker 与空间叠图（表达图/组织底图可读，不能读图时给坐标散点图）→ 配体受体（`squidpy.gr.ligrec` 或 LIANA；**探索性**，图注/报告标注）→ 去卷积（只有提供单细胞参考时用 cell2location/RCTD 或明确标注的简化方法；无参考不做并写明，禁止玩具参考）。

### 3.2 数据集与预登记标准

| 数据集 ID | 来源/许可（获取前核对） | 用途 | 预登记标准 |
|---|---|---|---|
| `sp_dlpfc` | Maynard 2021 spatialLIBD 人 DLPFC（2–3 张切片，优先 151673，记录样本号/URL/许可；人工 6 层 + WM 标注） | 有人工层标注真值 | ① 空间域 ARI（vs 人工层标注）≥ 0.35（文献：表达聚类 ARI 约 0.2–0.5，BayesSpace/SpaGCN 0.4–0.6，151673 BayesSpace 约 0.553；取 0.35 为最低可接受线并报告实测）；② NMI 同时报告；③ 与 R BayesSpace 对照的 ARI（两引擎空间域一致性）≥ 0.30；④ SVG top-100 重叠（Python Moran's I vs R 同方法或 BayesSpace 特征）≥ 0.50（如实现条件不同写明口径）；⑤ 复现哈希一致、预算内。 |
| `sp_mouse_brain` | 10x Visium 小鼠脑（CC-BY-4.0；squidpy `datasets.visium_hne_adata` 或 10x 官网） | 无严格真值，解剖 marker 核对 | ① 能读取 spots/基因/坐标/组织图像（图像可缺省）；② Prox1、Satb2、Mbp、Plp1 的 Moran's I > 0 且 BH FDR < 0.05，且在海马/皮层/白质区域富集方向正确（定性 + 区域均值统计核对）；③ 至少 15 张图含空间叠图；④ 复现哈希一致、预算内。 |
| `sp_simulated` | R `SRTsim`（如本机可装）或 Python 自写空间模拟（固定 seed，带已知空间域与已知 SVG；脚本+真值表入库，矩阵放 `.cache/`） | 已知真值 | ① 空间域 ARI ≥ 0.80；② 已知 SVG 召回 ≥ 0.70（FDR 5%，至少 20 个真值 SVG 且效应量可检）；③ 邻域富集/共现输出非空且可复现；④ 复现哈希一致。 |

### 3.3 引擎对照与指标

- Python 主引擎（scanpy + squidpy）vs R（BayesSpace 1.22.0 + SpatialExperiment；若 BayesSpace 运行超时可用缩减 MCMC 迭代并写明）：
  - 空间域 ARI（同一 K=7 层、同一批 spots）≥ 0.30（或如实写偏差）；
  - SVG top-100 重叠 ≥ 0.50（同一 Moran's I 口径；若 R 采用不同 SVG 方法，需将口径写清并仅作参考不做硬判）；
  - 性能预算：单张 Visium（约 3–4 千 spot）主流程 ≤ 120 s、峰值 RSS ≤ 4 GiB；R 参考实现耗时单列，不计入主流程预算但必须记录实际值。
- 复现：固定 seed 两次运行核心输出哈希一致。
- crosscheck 主张包至少 24 项（spots、基因、过滤后 spots、簇数、各簇 spots、SVG 数/top 基因、邻域富集/共现摘要、空间域指标等），`REFUTED = 0`。
- 交付当量：空间报告 ≥ 15 张图，单细胞报告 ≥ 20 张图（按实际写，不降；缺类型如实列出）。

### 3.4 依赖预登记

Python：`squidpy`(BSD-3)、`scanpy`(BSD-3)、`anndata`(BSD-3)、`spatialdata`(BSD-3，如需要)、`plotly`(MIT，前端交互图)、`scikit-learn`、`scipy`、`matplotlib`、`PIL`/`imageio`。
R：`BayesSpace`(GPL-3，独立调用)、`SpatialExperiment`、`scran`、`SingleCellExperiment`、`SRTsim`（许可证核实后使用，如可用）。
GPL/AGPL 许可包只在交付流程中通过独立进程调用，不复制代码进 MIT 核心仓库；逐项登记 `docs/THIRD_PARTY.md` 与 `docs/BORROW_LOG.md`。

## 4. 交付结构（两个新模态与既有模态统一）

统一骨架（详见 `docs/DELIVERY_LAYOUT.md`）：

```
<项目>_delivery/
├─ 00.ReadMe.html
├─ 01.RawData/README.md
├─ 02.QC/README.md
├─ … 按模态编号目录，每个目录内含 README.md
├─ 98.SupFile/
├─ 99.Report/report.html, methods_zh.md, methods_en.md, figures.html
└─ MD5.txt
```

每个编号目录 `README.md` 必须同时含中文与英文说明：这个模块回答什么问题、每个文件是什么、怎么读、方法与阈值。顶层 `00.ReadMe.html` 含交付说明与文件索引；`MD5.txt` 含全部文件 sha256；`result_tree.html` 保留；旧版路径通过符号链接或 `delivery.json` 映射兼容，不得让已通过的 4 个数据集 gate 回归失败。

## 5. 文献依据（阈值冻结时参考）

- Maynard et al. 2021 DLPFC / spatialLIBD 人工层标注；Zhao et al. BayesSpace（sample 151673 BayesSpace ARI ≈ 0.553，Louvain ≈ 0.332；综述 DLPFC 表达聚类约 0.2–0.5，空间方法可达 0.4–0.6）。
- Squidpy 官方 Visium H&E 教程与 Moran's I / 邻域富集 / co-occurrence / ligrec 文档；`squidpy.gr.spatial_autocorr` 置换检验与 BH FDR。
- Squair et al. 2021 Nat Commun 与 Junttila et al. 2022 Brief Bioinform：多样本单细胞差异表达应使用 pseudobulk（DESeq2/edgeR）或带受试者随机效应模型；单细胞 Wilcoxon 会产生大量假阳性。
- IBRAP benchmark（Brief Bioinform 2023）：Splatter 模拟数据上 pipeline 平均 ARI 约 0.912，支持将模拟聚类 ARI 阈值设为 0.85。
- scIB benchmark（Nature Methods 2021）与 Tran et al. 2020 Genome Biology：Harmony 在快速批次整合上表现稳健，是 CPU 小数据的首选；scVI 作为可选第二对照。

## 6. 未做/路线图（预登记时明确）

- FASTQ→矩阵上游：不做、不报价。
- Visium HD、Slide-seq：本轮不做，写入 `docs/CLIENT_ONE_PAGER.md` 路线图。
- PICRUSt2（16S）：暂不做，写路线图。
- KEGG 内置：暂不做，许可证待核。
- 单分子分辨率（MERFISH/Xenium）扩展：如本轮未能以公开小样本完成端到端验证，标 `[~]` 并写原因，不得在 gate 中标通过。