# 诺禾对照账本（PARITY_LEDGER）

> 日期：2026-12-19 · Epic V2-A · 对应账本：`docs/parity/{rnaseq,amplicon,metabolomics,scrna,spatial,multi_omics}.csv` 与 `docs/parity/floors.json` · 检查器：`scripts/parity_check.py`（自测接入 `make check`）

## 1. 红线与脱敏说明

- **只读目录结构与文件计数**：本机两份诺禾真实交付只做 `os.walk`/目录名与文件名统计，**从不读取文件内容**，不复制任何数据进仓库，不把项目编号、样本名、比较组名写进任何入库文件。
- 账本中一律写作「诺禾标准转录组交付（本机只读计数）」与「诺禾 16S V34 交付副本（本机只读计数）」；RNA-seq 的多比较一律写成「4 个比较」，16S 样本一律写成 `sample`（源文件名本身就是 `*.sample.*` 占位）。
- 公开样例只取厂商公开结果展示页/说明页的**层级结构**作为出处，不复制正文或图表；访问日期均为 **2026-12-19**。
- 未跑过/未取得实物计数的项目一律标「未验证」或「提案」；没有用推算数字冒充实测。

## 2. 计数口径（`scripts/parity_check.py` 与 `floors.json` 同口径）

1. **总文件数**：交付包内所有普通文件（递归，含所有扩展名与无扩展名文件）。
2. **不同图数**：扩展名 `png/pdf/svg/jpg/jpeg`，按**相对路径去掉扩展名后的 stem** 去重（同 stem 多格式只计 1；不同目录的同 stem 视为不同图）。
3. **不同表数**：扩展名 `tsv/csv/xls/xlsx`，按相对路径去掉扩展名后的 stem 去重（同上；`txt/biom` 不在此口径内，另在备注说明）。
4. **各编号目录**：交付包顶层以数字开头的目录（如 `0.SupFile`、`3.Quant`、`02.FeatureAnalysis`、`98.SupFile`）的文件/图/表数；包根文件单列。
5. **覆盖判定**：账本中非排除行的 `our_status` 不得为 `无`（排除行的 `notes` 含 `上游` / `可选插件` / `说明文件` / `镜像` / `非独立分析层级` / `非分析层级` / `本机副本未包含`，标记列表在 `floors.json.excluded_note_markers`）；同时 `required_levels` 指定的编号目录必须存在且非空。
6. 退出码：`0` 达标；`2` 低于地板或存在覆盖缺口；`1` 自测失败/运行错误。

## 3. 实测：诺禾 bulk RNA-seq 交付（只读目录计数）

实见两个顶层目录：`Result_*`（8,970 文件）与 `Report_*`（3,030 文件，HTML 报告及 `src` 资源，含与 Result 重复的图/表镜像）。**合计 12,000 文件**。扩展名分布：
PNG 6,306 / HTML 2,391 / CSS 738 / PDF 728 / TSV 681 / XLS 481 / SVG 293 / JPEG 235 / TXT 84 / JS 19 / RPT 15 / CLS 15 / 无扩展名 8 / FA 4 / BAK 2（合计 12,000）。

### 3.1 大层级与子层级计数（不同图/表按第 2 节口径）

| 大层级 | 文件数 | 不同图 | 不同表 | 子层级拆解 | 上游/下游 |
|---|---:|---:|---:|---|---|
| Result 根 | 2 | 0 | 0 | `readme.txt`、`result_tree.html` | 说明 |
| 0.SupFile | 17 | 3 | 7 | 根 11（6 xls+4 fa+1 readme）、GOclassification 3（2 图+1 txt）、KEGGclassification 3（1 图+1 表） | 下游 |
| 1.QC | 399 | 132 | 2 | 1.Error 132/44 图、2.GC 132/44、3.Filter 132/44、4.Stat 2 表、readme 1 | 上游，不做 |
| 2.Mapping | 135 | 44 | 2 | 1.Region 132/44 图、2.Stat 2 表、readme 1 | 上游，不做 |
| 3.Quant | 31 | 7 | 16 | 1.Count 0（空目录）、2.Correlation 9/3 图/3 表、3.Distribution 5/2 图/1 表、4.coExpression_venn 16/2 图/12 表、readme 1 | 下游 |
| 4.Differential | 56 | 12 | 34 | 1.deglist 17/5 图/12 表（4 比较各 all/up/down+火山）、2.venn 12/2 图/6 表、3.cluster 15/5 图/5 表、4.Annotation 11 表、readme 1 | 下游 |
| 5.Enrichment | 7,343 | 4,306 | 459 | 1.GO 322/120 图/22 表（ORA 266 / GSEA 56）、2.KEGG 6,843/4,142 图/393 表（ORA 4,597 / GSEA 2,246）、3.Reactome 164/44 图/32 表（ORA 96 / GSEA 68）、4.PPI 12 表、readme 2 | 下游（KEGG 可选插件） |
| 6.AS | 771 | 400 | 20 | 2.dasplot 750/400 图、1.daslist 20 表、readme 1 | 上游，不做 |
| 7.SNP | 109 | 5 | 93 | 1.snpsite 88 表、2.snpeff 0（空目录）、3.stat 20/5 图/5 表、readme 1 | 上游，不做 |
| 8.WGCNA | 107 | 19 | 3 | 1.软阈值选择 3/1 图、2.模块划分 4/2 图、3.模块特征及表达模式 57/16 图/3 表、4.调控网络文件 42 txt、readme 1 | 下游 |
| Report/src | 3,030 | 1,419 | 526 | HTML 报告与静态资源（含结果镜像，非独立分析层级） | 报告装配 |

### 3.2 核心下游基线与地板（去 KEGG 逐通路图、去上游、去报告镜像）

- 核心下游 = `0.SupFile(17) + 3.Quant(31) + 4.Differential(56) + 5.Enrichment 的 1.GO(322)/3.Reactome(164)/4.PPI(12) + 8.WGCNA(107)` = **709 文件**；不含 `5.Enrichment` 说明文件 2 个、KEGG 6,843、1.QC/2.Mapping/6.AS/7.SNP 与 Report 镜像。
- 同口径实测：**不同图 205、不同表 126**（`rnaseq.csv` 核心行合计已由生成脚本断言：709 / 205 / 126）。
- 地板按 brief 提案与实测取高：**文件数 ≥ 709、不同图 ≥ 300、不同表 ≥ 150**（205 < 300、126 < 150，故取提案值；文件数取实测 709）。KEGG 逐通路图涉商业授权，默认关闭的可选插件，**不计入地板**（许可证决策待作者拍板）。
- 账本登记 43 行：非排除必需行 19，其中 `有 4 / 部分 5 / 无 10`，覆盖 47.4%（`有+部分` 计覆盖）；必需编号目录 `0.SupFile/3.Quant/4.Differential/5.Enrichment` 已有、`8.WGCNA` 缺失。主要缺口：GO 三分类 DAG/bar 与独立 GO 点图、Reactome ORA/GSEA、PPI、WGCNA 全部 4 个子层级、Venn/共表达交集、全基因 GO/KEGG 分类图。

## 4. 实测：诺禾 16S V34 交付副本（只读目录计数）

本机副本实见 122 文件（86 xls + 33 txt + 3 biom）、80 个目录，**图在 NovoMagic 云平台现生成，本机不同图 0**。按本脚本表口径（`tsv/csv/xls/xlsx`）**不同表 86**；若按诺禾「表格类文件」全口径（含用于矩阵/元数据的 33 txt 与 3 biom）为 122。

| 编号层级 | 文件数 | 不同图 | 不同表（脚本口径） | 子目录拆解 |
|---|---:|---:|---:|---|
| 02.FeatureAnalysis | 34 | 0 | 24 | tables 30（24 xls+3 txt+3 biom）、featureTable_qzv 2（license txt）、denoisingTable_qzv 2（license txt） |
| 03.TaxonVisual | 6 | 0 | 0 | heatmap 6 个矩阵 txt |
| 04.AlphaDiversity | 8 | 0 | 7 | visual_rarefaction 7 xls（chao1/dominance/goods_coverage/observed_features/pielou_e/shannon/simpson）、alpha_index_table 1 txt |
| 05.BetaDiversity | 14 | 0 | 10 | beta_pca 1、beta_pcoa 4（weighted/unweighted_unifrac/jaccard/bray_curtis）、beta_nmds 4、beta_dca 1、beta_distance 4（ordination txt） |
| 07.CorrelationAnalysis | 6 | 0 | 0 | micropita 5（extreme/distinct/discriminant/diverse/representative txt）、network 1（igraph.calculate.txt） |
| 08.FunctionPrediction | 54 | 0 | 45 | picrust2：tables 18、barplot 9、heatmap 18（9 txt+9 xls）、pca 9 |
| **合计** | **122** | **0** | **86** | 33 txt + 3 biom 另计辅助/矩阵文件 |

- 编号层级说明：brief 所称「8 个编号层级」在本机副本中实见 **6 个**（02/03/04/05/07/08），**01/06 无对应编号目录**（未虚增）；云平台模块树其余模块（数据信息管理、物种可视化、进化分析、物种注释与评估、群落结构、统计检验、MicroPITA、功能预测、关联分析、个性化呈图方案）已按 brief 在 `amplicon.csv` 逐行登记，本机副本无独立目录的模块其 `novogene_files` 留空并在 `notes` 说明，避免与 6 个编号层级重复计数。
- 账本登记 22 行：全部为必需行（无排除行），`有 1 / 部分 7 / 无 14`（`有+部分` 覆盖率 36.4%）。我方基线仅覆盖组成图/热图/PCoA/4 法差异丰度共识/Picrust2 以外极少项；缺口包括 beta PCA/NMDS/DCA、UniFrac、MicroPITA、共现网络、PICRUSt2 全模块、进化树、物种注释评估、关联分析、个性化呈图等。

## 5. 公开样例检索：其余四个模态

> 四个模态均**未取得本机实物**；公开页只给出分析项/模块层级，未给出文件/图/表计数，因此 `novogene_*` 三列**留空**，`notes` 统一注明「公开样例未取得文件计数」，层级出处如下：

| 模态 | 层级来源（访问日期 2026-12-19） | 主要层级/模块 | 是否取得计数 |
|---|---|---|---|
| 代谢组 | 诺禾非靶向代谢组结果展示页 `https://cn.novogene.com/novo/fbxdx_jgzs_271.html`；诺禾类靶向代谢组结果展示页 `https://www.novogene.cn/novo/lbxdx_jgzs_274.html`；美吉代谢组云分析 `https://www.majorbio.com/flow/detail/323` | 标准分析：代谢物分类饼图、PCA、PLS-DA、火山图、火柴杆图、箱线图、小提琴图、K-Means、相关性图/和弦图、Z-score、层次聚类、代谢通路富集、KEGG 调控网络、GSEA、ROC；个性化：阶段特异性、WGCNA；多组学关联：代谢-转录/蛋白相关、CCA、代谢-微生物相关、差异代谢物-基因互作网络、共同 pathway 图。美吉：7 大分析模块（样本背景、预处理、样本比较、代谢物注释、差异代谢物、代谢集、高级分析） | 否（仅模块/分析项） |
| scRNA | 诺禾 10x 单细胞结果展示 `https://cn.novogene.com/novo/10xdxbzlz_jgzs_210.html`；诺禾单细胞转录组结果展示 `https://www.novogene.cn/novo/dxb_jgzs_82.html`；诺禾单细胞 Flex/微生物单细胞结果展示 `https://www.novogene.com/novo/vitawswdxbzlzcxcp_jgzs_486.html`；美吉单细胞转录组云分析 `https://www.majorbio.com/flow/detail/299` | UMAP/tSNE 降维、差异基因 violin/tSNE/UMAP 展示、细胞群定义（fast-celltype/SingleR/SCINA）、拟时/轨迹、细胞通讯（CellPhoneDB）、PySCENIC 转录因子、受配体；美吉 25+ 分析项 | 否（仅模块/分析项） |
| 空间 | 诺禾 10x Visium FFPE 结果展示 `https://cn.novogene.com/novo/10xvisiumffpe_jgzs_380.html`；美吉空间转录组云分析 `https://www.majorbio.com/flow/detail/359` | 诺禾 10 项：聚类分析（单/多样本）、高变基因、差异表达、差异基因空间位置分布、差异基因富集（GO/KEGG/Reactome）、spot 定义（SingleR/clustermole）、轨迹分析、受配体、拷贝数（inferCNV）、肿瘤特征（GSVA）。美吉：10 大基础功能板块、23+ 分析项、SingleR/SCINA/反卷积 | 否（仅模块/分析项） |
| 多组学 | 诺禾多组学联合分析 `https://cn.novogene.com/novo/dzw_cpjs_321.html`；诺禾非靶向代谢组多组学关联分析 `https://cn.novogene.com/novo/fbxdx_jgzs_271.html` | 基因组+转录组+代谢组、基因组+转录组+表观、重测序+代谢组/甲基化、eQTL/GWAS-eQTL/TWAS、mGWAS、代谢-转录/蛋白相关性、CCA、代谢-微生物相关、差异代谢物-差异基因互作网络/共同 pathway 图 | 否（仅模块/分析项） |

- 四模态账本均为「公开样例未取得文件计数，按公开分析项与已有实现登记（未验证）」：`metabolomics.csv` 18 行（有 5 / 部分 2 / 无 11，覆盖 38.9%）；`scrna.csv` 14 行（有 9 / 部分 3 / 无 2，覆盖 85.7%，缺口为富集仅 GSEA/GO、细胞通讯仅探索性无图、转录因子、拷贝数等）；`spatial.csv` 15 行（有 8 / 部分 3 / 无 4，覆盖 73.3%，缺口为差异基因富集、轨迹、拷贝数、肿瘤特征、spot 注释与邻域外的高级项）；`multi_omics.csv` 13 行（全部 `无`，覆盖 0%）。

## 6. 我方基线实测（demo_ready，清理前基线）

命令：`python3 scripts/parity_check.py --modality <m> --package demo_ready/<pkg>/delivery --json /tmp/...`（2026-12-19，统计口径同第 2 节；**为清理/补齐前基线**，未因本账本改动既有交付包）。

| demo_ready 交付包 | 模态 | 总文件数 | 不同图 | 不同表 | parity_check 退出码 | 备注 |
|---|---|---:|---:|---:|---:|---|
| `rnaseq_o19/delivery` | rnaseq | **95** | **25** | **13** | 2（未达标） | 按相对路径 stem 计 25；其中 4.Differential/plots 与 5.Enrichment/plots 重复图、0.SupFile/reference_consistency 复算副本使同图跨目录重复计数；按文件名去重则为既有基线 15 张（不变量未被破坏）。缺失 `8.WGCNA`，账本覆盖 47.4%，三项地板均未达（95<709、25<300、13<150） |
| `amplicon_dietswap/delivery` | amplicon | **89** | **18** | **23** | 2（未达标） | 18 图与既有基线一致；无 Nouveau 编号层级（仍为旧骨架 0.SupFile…6.Report），三项地板均未达（89<122、18<60、23<86），账本覆盖 36.4% |
| `metabolomics_nutrimouse/delivery` | metabolomics | 67 | 13 | 14 | —（未单独入本任务实跑） | 参考基线：13 图与既有基线一致 |
| `scrna_pbmc3k/delivery` | scrna | 109 | 21 | 38 | —（未单独入本任务实跑） | 参考基线：21 图与既有基线一致 |
| `spatial_dlpfc/delivery` | spatial | 88 | 20 | 13 | —（未单独入本任务实跑） | 参考基线：20 图与既有基线一致 |


## 7. 建议地板数字（已写入 `docs/parity/floors.json`）

| 模态 | 诺禾实测（files / 图 / 表） | 建议地板（files / 图 / 表） | 口径与状态 |
|---|---|---|---|
| rnaseq | 709 / 205 / 126（核心下游，去 KEGG 逐通路图） | **709 / 300 / 150** | 实测 + brief 提案取高；`verified: true`。文件 ≥709、不同图 ≥ max(205,300)=300、不同表 ≥ max(126,150)=150；KEGG 6,843 不在内 |
| amplicon | 122 / 0 / 86（另 122 表格类文件全口径） | **122 / 60 / 86** | 文件与表用本机实测同口径；**图 ≥60 为提案**（NovoMagic 12 模块 × 每模块 ≥5 图），云平台未实测，`verified: false`；覆盖要求 6 个已见编号目录 + 云模块树全部登记 |
| metabolomics | 未取得公开计数 | **120 / 60 / 40** | 提案：按公开 18 标准分析 + 2 个性化 + 5 多组学关联、美吉 7 模块估算；未验证 |
| scrna | 未取得公开计数 | **150 / 80 / 50** | 提案：按公开 13 类下游层级估算；未验证 |
| spatial | 未取得公开计数 | **120 / 60 / 40** | 提案：按公开 10+ 下游层级估算；未验证 |
| multi_omics | 未取得公开计数 | **80 / 40 / 25** | 提案：按公开 13 类整合分析项估算；未验证 |

覆盖类地板（全模态）：诺禾下游每一子层级在账本中状态不得为 `无`（100% 覆盖）；RNA-seq 另需超出分析族 ≥ 6（GSVA/ssGSEA、TF 活性、免疫浸润/去卷积、临床/表型关联、机器学习标志物、多组学整合），由后续 Epic 实现并以账本/报告验收，不在文件扫描脚本内判定。

## 8. 缺口清单（V2 补齐前基线；补齐后实测见 §11）

- **rnaseq（必需 19 项中 10 项无 / 5 项部分）**：无——全基因 GO 分类图、3.Quant 共表达 Venn、4.Differential 比较 Venn、5.Enrichment 的 Reactome（ORA+GSEA）与 PPI、8.WGCNA 全部 4 子层级；部分——3.Quant/1.Count（仅占位 readme）、4.Differential/3.cluster、4.Differential/4.Annotation、5.Enrichment/1.GO ORA 与 GSEA（仅通用/Hallmark GSEA，缺 GO 三分类 DAG/bar 与独立 GO 点图）。KEGG 逐通路图按许可证默认关闭。
- **amplicon（必需 22 项中 14 项无 / 7 项部分）**：无——qzv 导出、进化树/UPGMA、物种注释评估、beta PCA/NMDS/DCA、MicroPITA、共现网络、关联分析、PICRUSt2（tables/barplot/heatmap/pca）、个性化呈图；部分——数据信息管理、FeatureAnalysis 特征表（缺多级/相对/even/biom）、Alpha（缺 4 个指数与稀释曲线）、beta PCoA（缺 UniFrac）、beta 距离（有表无热图）、群落结构、统计检验（缺 ANOSIM/MRPP/LEfSe/RF/韦恩）。
- **metabolomics**：缺代谢物分类注释、OPLS-DA、火柴杆/小提琴、K-Means、相关性/和弦、KEGG 调控网络、GSEA、ROC、阶段特异性、WGCNA、全部多组学关联；通路富集与聚类/Z-score 仅部分。
- **scrna**：缺 PySCENIC 转录因子、inferCNV 拷贝数；富集（无 KEGG/Reactome）、细胞通讯（探索性无图）、多分组比较（无 Venn/时间序列自动展开）仅部分。
- **spatial**：缺差异基因富集（GO/KEGG/Reactome）、轨迹、inferCNV 拷贝数、肿瘤特征 GSVA；spot 定义（仅参考去卷积）、受配体（探索性）、组织结构度量仅部分。
- **multi_omics**：13 类整合分析项全部未实现（整合 QC、转录-代谢/蛋白关联、CCA、代谢-微生物关联、互作网络、共同 pathway、WGCNA、MOFA2、mixOmics DIABLO、共识聚类、跨组学评分、整合报告）。

## 9. 未验证项 / 待作者事项

1. **16S 云平台图表数未实测**：本机副本只有 122 个表格类文件（脚本口径 86 表），图在 NovoMagic 云平台现生成；`图 ≥60` 是提案，需云端导出或客户样例校准。本机副本缺 01/06 编号目录，缺失层级按云模块树登记。
2. **代谢组 / scRNA / 空间 / 多组学未取得公开样例文件计数**：仅取得公开结果展示页的模块/分析项层级与出处 URL（访问日期 2026-12-19）；四个模态的文件/图/表地板均为**提案（未验证）**，待取得实物或公开样例后校准。
3. **我方 `our_*` 为基线估算**：来自清理前 `demo_ready` 实测与按能力拆分估算；补齐后（Epic V2-B 起）须用 `parity_check.py` 实跑并以实际交付包数字更新 CSV。
4. **脚本能力边界**：只核对文件数、不同图/表、编号目录与账本覆盖；不判断图是否有信息量、是否近重复、是否凑数（由独立反凑数抽查/评审负责），也不核对报告解读文字与方法参数。是否按 `有+部分` 计覆盖已固定为当前口径。
5. **许可证**：KEGG 逐通路图与 CIBERSORT 默认关闭（可选插件），商业交付启用条件待作者在 `NEEDS_AUTHOR.md` 拍板；本账本不擅自启用。
6. **Demos 未达标为预期基线**：`rnaseq_o19` 与 `amplicon_dietswap` 实跑均退出码 2，说明检查器能如实报出缺口；`make check` 只跑 `parity_check.py --self-test` 的合成数据自测，不依赖真实数据。

## 10. 自测与验收命令（本任务执行记录）

```text
python3 scripts/parity_check.py --self-test                         # parity_check self-test: OK (17 checks)
python3 scripts/parity_check.py --modality rnaseq --package demo_ready/rnaseq_o19/delivery
  -> 95 文件 / 25 图 / 13 表，缺失 8.WGCNA，覆盖 47.4%，退出码 2
python3 scripts/parity_check.py --modality amplicon --package demo_ready/amplicon_dietswap/delivery
  -> 89 文件 / 18 图 / 23 表，6 个编号目录缺失，覆盖 36.4%，退出码 2
PYTHONPATH=. .venv/bin/python -m unittest tests.test_parity -v   # 7 tests OK
python3 scripts/precommit_check.py                                # precommit_check: ok
make check                                                        # 含 parity self-test，make check: OK（退出码 0）
```


## 11. V2 补齐后实测（2026-12-19）

以下为 V2（Epic A–G）完成后各模态实际交付包经 `scripts/parity_check.py` 扫描的结果（均在 `.cache` gate 测试/公开自测产物上实跑；真实数据只读，未入库）：

| 模态 | 实测交付 | 文件（地板） | 不同图（地板） | 不同表（地板） | 账本覆盖 | 部分覆盖项 | parity 退出码 |
|---|---|---:|---:|---:|---:|---|---:|
| bulk RNA-seq (`rnaseq_o19`) | 1007 | 349 (≥300) | 264 (≥150) | 100.0% (19 必需) | 3 部分（3.Quant Count、共表达 Venn、Annotation 维度） | 0 |
| 16S (`amplicon_dietswap`) | 437 | 113 (≥60) | 166 (≥86) | 100.0% | 4 部分（注释/qzv/进化/个性化，部分按可选插件排除） | 0 |
| 代谢组 (`metabolomics_nutrimouse`) | 336 | 104 (≥60) | 89 (≥40) | 100.0% | 条件能力与非核心项按诚实降级记部分 | 0 |
| scRNA (`sc_pbmc3k`) | 368 | 117 (≥80) | 104 (≥50) | 100.0% | 3 部分（CellPhoneDB 受配体、AUCell TF 活性、inferCNV 代理） | 0 |
| 空间 (`sp_dlpfc`) | 324 | 98 (≥60) | 84 (≥40) | 100.0% | 3 部分（CellPhoneDB 受配体、marker 相对去卷积、inferCNV 代理） | 0 |
| 公开数据集一键（GSE52778 airway，人 bulk，`--geo` + `--palette npg`） | 1159 | 399 | 320 | rnaseq 100.0% | 同上（3 项部分） | 0 |

补充验收事实：
- 已知真值与独立参考对照：bulk 各深度族、16S、代谢组、scRNA、空间、多组学均有合成已知真值测试 + 独立 R 参考（或 R/Python 参考）并在测试中执行；具体测试名与命令见各 `tests/test_*_deep.py` / `tests/test_rnaseq_*.py`。
- 未验证/边界：KEGG 与 CIBERSORT 仍默认关闭（见 `NEEDS_AUTHOR.md`）；scRNA/空间 CNV、空间/代谢组去卷积等为代理/探索性方法，不冒充完整 inferCNV/CellPhoneDB/cell2location；多组学样本级模式仅有合成数据实跑（公开 omt 无样本级矩阵）；空间 gate 峰值 RSS 3.87GB 接近 4GB 预算上限。
- 复现命令：
  ```bash
  python3 scripts/parity_check.py --modality rnaseq --package .cache/gate_test_rna3/rnaseq_o19/run1/project/results
  python3 scripts/parity_check.py --modality amplicon --package .cache/gate_test_amp/amplicon_dietswap/run1/delivery
  python3 scripts/parity_check.py --modality metabolomics --package .cache/gate_test_metab/metabolomics_nutrimouse/run1/delivery
  python3 scripts/parity_check.py --modality scrna --package .cache/gate_test_sc/sc_pbmc3k/run1/delivery
  python3 scripts/parity_check.py --modality spatial --package .cache/gate_test_sp/sp_dlpfc/run1/delivery
  ```
