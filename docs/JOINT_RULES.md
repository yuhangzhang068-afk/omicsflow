# JOINT_RULES — bulk + 单细胞联合分析预登记规则（F2b，J1 前写入）

> 依据：`_briefs/standards/22_OmicsFlow联合分析执行包_20261220.md` §4。
> **本文件的阈值与方案在运行 J1（去卷积与 known-truth）之前写入；事后不得调整，未达标记为 deviation 并如实报告。**
> 预登记日期：2026-12-21（J0 完成后、J1 运行前）。

## 1. 数据与参考

- 单细胞参考：E-MTAB-5061（Segerstolpe 2016）原始 counts 列（`pancreas_refseq_rpkms_counts_3514sc.txt` 第 3517–7030 列 = 3,514 个细胞的 raw read counts），配 `E-MTAB-5061.sdrf.txt`。
  - 细胞筛选：`Characteristics [single cell quality] == "OK"`（2,209 个细胞；`OK, filtered` 与 `not OK` 排除）。
  - 基因筛选：剔除 92 个 ERCC spike-in（符号以 `ERCC_` 开头，如 `ERCC_30000:mix1_7500:mix2`）与 `eGFP`，保留 26,178 个 RefSeq 基因行；重复基因符号保留首次出现，得到 **25,453 个唯一基因符号**（与 MuSiC 教程 `EMTABsce_healthy.rds` 的 25,453 个基因完全一致）。
  - 主参考：健康供体（`Factor Value [disease] == "normal"`）且 6 大细胞类型（alpha / beta / delta / gamma / acinar / ductal，SDRF 标签去 ` cell` 后缀）的质控 OK 细胞，共 **995 个细胞**（alpha 443、beta 171、delta 59、gamma 75、acinar 112、ductal 135）。SDRF 中健康 OK 细胞共 1,097 个（与教程细胞数一致）；其余 102 个为非 6 大类细胞，MuSiC `select.ct` 与传统流程均不纳入 6 类比例估计。
  - 参考对象：`SingleCellExperiment`，`counts` 为原始读数；`colData` 含 `sampleID`（供体）、`SubjectName`、`cellType`（6 类）。
- Bulk 数据：GSE50244（Fadista 2014）预处理 ExpressionSet `GSE50244bulkeset.rds`（32,581 特征 × 89 样本）；`bulk.mtx = exprs(eset)` 原始 counts 直接输入 MuSiC（`normalize = FALSE`，包默认）与 BisqueRNA。
- 分组（J1 组间差异与 J2 对照）：按 MuSiC 教程口径 `Disease = ifelse(HbA1c > 6.5, "T2D", "Normal")`；HbA1c 缺失的 12 个样本保留在 89 样本比例表中、不进入分组检验与回归（回归 n=77：Normal 66、T2D 11）。

## 2. 方法

- 主方法 MuSiC 1.0.0：`music_prop(bulk.mtx, sc.sce, clusters = "cellType", samples = "sampleID", select.ct = c("alpha","beta","delta","gamma","acinar","ductal"), verbose = FALSE)`；主输出 `Est.prop.weighted`，同时保存 `Est.prop.allgene`（NNLS）作基线。
- 副方法 BisqueRNA 1.0.5：`ReferenceBasedDecomposition(bulk.eset, sc.eset, cell.types = "cellType", subject.names = "SubjectName", use.overlap = FALSE, old.cpm = TRUE, verbose = FALSE)`（两数据集供体不重叠，`use.overlap = TRUE` 会因无重叠供体报错）；sc ExpressionSet 由同一 995 细胞 × 25,453 基因参考构建（`counts`）。输出 `bulk.props`（细胞类型 × 样本），转置为样本 × 6 类。
- 两方法在同一参考、同一 bulk 矩阵上运行；均通过 `Rscript --vanilla` 外部调用。

## 3. Known-truth 预登记方案

- 测试细胞池：E-MTAB-5061 **T2D 供体**质控 OK 的 6 大类细胞（与健康参考细胞完全无重叠；alpha 443、beta 99、delta 55、gamma 122、acinar 73、ductal 251，共 1,043 个）。
- 合成 pseudo-bulk：`set.seed(123)`；生成 **N = 50** 个 pseudo-bulk。每个：
  1. 总细胞数 `n_total ~ Uniform{40, 41, ..., 80}`（与 GSE50244 bulk 文库大小同量级：单细胞总计数中位数约 3.3×10^5，60 个细胞约 2×10^7，bulk 中位数约 1.97×10^7）；
  2. 真实比例 `p ~ Dirichlet(1,1,1,1,1,1)`（6 个 `Gamma(1,1)` 归一）；
  3. 各类细胞数 `n_c ~ Multinomial(n_total, p)`，`true_prop_c = n_c / n_total`；
  4. 每类有放回抽取 `n_c` 个该类型 T2D 细胞，把其原始 counts 相加得到 pseudo-bulk 向量（25,525 个参考基因），构成 `25,453 × 50` 的 bulk 矩阵；用于 MuSiC 与 BisqueRNA 去卷积（pseudo-bulk 需转为 ExpressionSet 供 Bisque）。
- 评估（逐方法）：对 `N × 6 = 300` 个（样本，细胞类型）预测值与真值：
  - `RMSD = sqrt(mean((p_hat - p_true)^2))`（整体均方根误差）；
  - `Pearson r`：300 对值的整体 Pearson 相关；
  - 逐细胞类型 `Pearson r`（50 个样本上的真值 vs 预测）与逐类型 RMSE；
  - 每样本比例行和与 1 的最大绝对偏差（检查归一化）。
- **预登记阈值（不得事后修改）**：
  - 主方法 **MuSiC**：整体 RMSD ≤ **0.10**；整体 Pearson r ≥ **0.85**；6 类中至少 **5 类**逐类 Pearson r ≥ **0.60**。
  - 副方法 **BisqueRNA**：整体 RMSD ≤ **0.15**；整体 Pearson r ≥ **0.70**。
  - 未达标记为 `deviation`，写明原因，不调阈值、不删结果。

## 4. 两方法一致性与教程对照（预先登记）

- 在 GSE50244 全部 89 个样本上比较 MuSiC（主）与 BisqueRNA（副）的 6 类比例：
  - 逐细胞类型 Pearson r（89 样本）及 6 类中位数；整体（89×6=534 对）Pearson r；逐类平均绝对差（mean |MuSiC − Bisque|）。
  - **预登记阈值**：逐类 Pearson r 中位数 ≥ **0.70**；整体 Pearson r ≥ **0.75**；未达标记 `deviation` 并分析原因。
- 与 MuSiC 官方教程（`xuranw.github.io/MuSiC`）已发表回归对照：beta 比例 ~ HbA1c + Age + BMI + Gender（n=77）。
  - 教程值（MuSiC）：HbA1c 斜率 `-0.061396`（SE 0.025403，t −2.417，p 0.0182），R² `0.2439`，Adjusted R² `0.2019`。
  - 教程值（NNLS）：HbA1c 斜率 `-0.0093214`（p 0.2057），R² `0.0574`。
  - **预登记一致性判据**：MuSiC 与 NNLS 的 HbA1c 斜率方向一致且与教程相差 ≤ 0.005；MuSiC R² 与教程相差 ≤ 0.03；NNLS R² 与教程相差 ≤ 0.03。超出则记 discrepancy 并解释（参考细胞为 995 个 6 大类健康细胞，教程 SCE 含 1,097 个健康细胞，非 6 大类 102 个细胞由 `select.ct` 排除；基因集合 25,453 与教程一致）。
- 组间差异（J1 输出）：6 类比例逐类做 Welch t 检验与 Wilcoxon 秩和检验，BH 校正 q<0.05；报告 T2D − Normal 均值差与 n。

## 5. 复现与交付

- 所有中间结果（比例表、回归表、组间检验表、known-truth 真值与指标、方法对照表）由 `omicsflow joint` 一条命令生成并写入交付包 `02.Deconvolution/` 与 `03.KnownTruth/`。
- 交付包不包含受再分发限制的原始数据；只含下载脚本与 SHA-256 哈希（`01.RawData/`）。
- 本轮不包含：Scissor 类表型相关亚群、BayesPrism（可选但跳过，见 `DECISIONS.md`）、CIBERSORT（许可限制，不接入）。

## 6. J2 预登记（bulk 映射与 muscat pseudo-bulk，运行前写入）

> 写入时间：2026-12-21 J1 完成后、J2 任何结果产生前。事后不修改方法、阈值或判据；结果不达或方向不一致时记为 `discrepancy`/`deviation` 并写明原因，不删除、不改判据。

### 6.1 输入

- bulk：GSE50244（Fadista）`exprs(GSE50244bulkeset.rds)` 原始 counts（32,581 基因 × 89 样本）；分组同 J1：`HbA1c > 6.5` 为 T2D，否则 Normal；HbA1c 缺失的 12 个样本排除，n=77（Normal 66、T2D 11）。
- 单细胞：E-MTAB-5061（Segerstolpe）质控 `OK` 的 6 大细胞类型细胞 2,038 个（25,453 基因；健康 995 + T2D 1,043；原始 counts，去 92 个 `ERCC_` spike-in 与 `eGFP` 并按首次出现去重，与 J1 参考同基因集）；10 个供体（H1–H6 normal，T2D1–T2D4 type II diabetes mellitus），供体与疾病分组不重叠。

### 6.2 Bulk 差异表达

- 方法：`limma` 3.68.5 的 **limma-voom**。`edgeR::DGEList(counts, group=group)`（group 因子 levels = `Normal`, `T2D`）；design `model.matrix(~ group)`（T2D − Normal）；`edgeR::filterByExpr(y, design)` 默认参数过滤基因；`edgeR::calcNormFactors(y)`（TMM）；`limma::voom(y, design)`；`limma::lmFit`；`eBayes`；`topTable(number=Inf, sort.by="none")`。
- 输出列：`gene, logFC, AveExpr, t, P.Value, adj.P.Val, B`（logFC 正 = T2D 高于 Normal）；保存全部过滤后基因。
- **差异基因判据（预先固定）**：`adj.P.Val < 0.05`（BH）；up = logFC > 0，down = logFC < 0。另记录 `adj.P.Val < 0.05 & |logFC| > 0.5` 的数量，仅作描述，不替代主判据。
- bulk 若存在重复基因符号，limma 输入前保留 `|t|` 最大（并列取首次出现）的一行用于 decoupleR 映射，并在 run json 记录；limma 差异表本身按原始行保存。

### 6.3 细胞类型 marker（单细胞健康参考）

- 使用 E-MTAB-5061 健康 995 个 6 大类细胞（与 J1 去卷积参考一致）× 25,453 基因。
- `scuttle::logNormCounts`（默认 size factor）→ `scran::scoreMarkers(sce, groups=cluster_id, lfc=0)`（scran 1.40.0；记录实际返回字段名；依赖函数已弃用提示以 suppressWarnings 处理）。
- 每类按 **`mean.logFC.cohen`（Cohen's d）降序**取 `mean.logFC.cohen > 0` 的前 **100** 个基因作为该类型 marker（并列按基因名升序保证稳定）；以 `mean.AUC` 作为附加字段一并保存。
- marker 表：`cell_type, rank, gene, cohen_d, auc`（及 `self.average`、`other.average` 等 scran 原字段选列）；decoupleR 网络 `source=cell_type, target=gene, mor=1`（共 6×100=600 条边）。

### 6.4 decoupleR：bulk 差异 → 细胞类型 marker 活性映射

- 输入矩阵 `mat`：bulk limma-voom t 统计量（基因 × 1 列，列名 `T2D_vs_Normal`；仅保留非 NA t 且为唯一 symbol 的行）。
- 方法：`decoupleR::run_ulm(mat, network, .source="source", .target="gene", .mor="mor", minsize=5)`（decoupleR 2.17.0，statistic = `ulm`）；输出 `statistic, source, condition, score, p_value`，按 6 类保存为 `decoupler_celltype_activity.tsv`。
- **方向一致性预登记**：
  - **核心检查**：bulk decoupleR 的 **beta marker 活性 `score < 0`**（T2D 相对 Normal 下调 beta marker），与 MuSiC 教程 beta 比例随 HbA1c 负相关（斜率 −0.061396，T2D 侧 beta 降低）以及 J1 MuSiC 组间差 beta（T2D − Normal = −0.1184）方向一致。若 `score >= 0`，记 `discrepancy`，写明原因；不修改判据、不删结果。
  - 其余 5 类与全部 6 类：逐类报告 decoupleR score 符号与 J1 MuSiC `mean_diff_t2d_minus_normal` 符号是否一致，记录一致数 /6 及不一致类型（描述性，不设额外阈值）。

### 6.5 muscat pseudo-bulk 差异

- 输入：E-MTAB-5061 质控 OK 6 大类 2,038 个细胞原始 counts（25,453 基因）；`SingleCellExperiment` colData：`cluster_id = cell_type`（6 类因子）、`sample_id = individual`（10 供体因子）、`group_id = Normal/T2D`（`normal` → Normal，`type II diabetes mellitus` → T2D；Normal 为参照）。
- 聚合：`muscat::aggregateData(sce, assay="counts", by=c("cluster_id","sample_id"), fun="sum", verbose=FALSE)` → 每类 25,453 基因 × 10 供体 pseudo-bulk counts。
- 差异：`muscat::pbDS(pb, method="edgeR", design=model.matrix(~ group_id, data=colData(pb)), coef=2, min_cells=3, filter="both", verbose=FALSE)`（muscat 1.26.0；coef=2 即 T2D − Normal）。`min_cells = 3` 预登记：某供体在该细胞类型少于 3 个细胞时从该类型检验中剔除；保留供体/细胞数逐类记录在 `pseudobulk_design.tsv`。
- **差异判据**：muscat 输出逐类局部 BH FDR（`p_adj.loc`；若实际字段名不同以 muscat 1.26.0 返回字段为准并在 summary 记录）`< 0.05`；up/down 以 logFC（T2D − Normal）符号划分。输出被检验基因全部结果列（`cell_type, gene, logFC, logCPM, F, PValue, p_adj.loc` 等）及每类检验基因数、显著数、up/down 数。
- 描述性对照（不设通过阈值）：
  - 逐类 muscat 与 bulk limma-voom 在共同基因上的 logFC Spearman 相关；
  - 每类 muscat 显著基因与 bulk DEG（adj.P.Val < 0.05）的重叠数；
  - 每类 muscat 与 bulk 共同显著基因的 logFC 方向一致比例；
  - pseudo-bulk DE 衡量各细胞类型内部状态变化（已按供体×类型聚合，去除了组成比例的影响）；与 MuSiC 教程比例趋势的对照沿用 §6.4（beta marker 在 bulk 中的方向）。若 beta 细胞内部 marker 基因在 muscat 中的方向与 beta 比例下降不一致，如实写明，不推断因果。

### 6.6 复算与验收

- 由 `omicsflow joint --stage mapping` 与 `--stage pseudobulk`（或 `--stage all`）生成 `04.BulkCellMapping/` 与 `05.PseudobulkDE/` 全部表与 json；不使用随机数，同输入重算应逐字节/数值一致（R/Python 版本记录在 run json）。
- J2 验收：bulk DE 表、marker 表、decoupleR 活性表、muscat 逐类 DE 表与 summary 齐全；beta decoupleR 方向与 MuSiC 教程 beta 趋势一致（不一致记 discrepancy）；两套结果可复算；测试通过。
