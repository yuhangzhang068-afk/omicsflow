# GSE52778 与原论文核对

原论文：Himes BE, Jiang X, Wagner P, et al. RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid
responsive gene that modulates cytokine function in airway smooth muscle cells. *PLoS ONE* 2014;9(6):e99625.
doi:10.1371/journal.pone.0099625（开放获取，CC BY）。
数据：GSE52778 / PRJNA229998，四个供体的原代人气道平滑肌细胞，1 µM 地塞米松（Dex）或对照处理 18 小时，
本核对用其中 untreated 与 Dex 共 8 个双端文库（SRR1039508/509/512/513/516/517/520/521）。

本文件第 1、2 节在第二套数据运行之前写定并单独提交，写定之后不增删条目、不改判定标准。

## 1. 分析设定（运行前固定）

- 代码：与 GSE60450 的运行使用同一个 git 提交，只换样本表（`datasets/gse52778/samplesheet.csv`）、参考与物种参数。
- 命令参数：`--organism human --group-column treatment --reference untreated --batch-column donor`（供体作配对协变量，
  与原文的配对设计对应）。参考为 GENCODE v47（转录本、GRCh38 基因组、注释）。
- “显著”= 结果表中 padj < 0.05；倍数取结果表的 log2FoldChange（正值表示 Dex 高于对照）。
- 原文用 Cufflinks + hg19 RefSeq，倍数写作 ln；换算 log2 = ln / ln 2。
- 判定取值：一致 / 不一致 / 无法核对。

## 2. 核对条目（运行前写定）

| 编号 | 原文结论 | 出处 | 判定标准 |
|---|---|---|---|
| D1 | 显著差异表达基因数为 316（BH 校正 P < 0.05） | 摘要、结果第一节 | 本次显著基因数在 316 的三分之一到三倍之间（105–948） |
| D2 | Table 1 中除 KCTD12 外 16 个基因在 Dex 下上调：C7、CCDC69、DUSP1、FKBP5、GPX3、KLF15、MAOA、SAMHD1、SERPINA3、SPARCL1、C13orf15、TSC22D3、CRISPLD2、PER1、ERRFI1、STEAP4 | Table 1 | 16 个基因全部 log2FC>0 且 padj<0.05；C13orf15 在 GENCODE 中记为 RGCC，按别名匹配；缺基因记为缺 |
| D3 | KCTD12 在 Dex 下下调 | Table 1 | log2FC<0 且 padj<0.05 |
| D4 | CRISPLD2 上调约 15 倍（ln 倍数 2.70，log2 约 3.9） | Table 1 | CRISPLD2 padj<0.05 且 log2FC 在 2.0 到 6.0 之间 |
| D5 | Table 1 的 17 个基因倍数很大（ln 倍数 2.4–5.0） | Table 1 | 17 个基因 \|log2FC\| 的中位数在 2.5 到 7 之间 |
| D6 | 已知糖皮质激素响应基因 DUSP1、KLF15、PER1、TSC22D3、FKBP5 在最显著之列 | 结果第一节 | 五个基因按 padj 排序都在全部基因的前 200 名内 |
| D7 | 差异基因富集于血管发育 | 结果第一节（DAVID 聚类） | GO BP 中上调（FDR<0.25）条目至少一条名称含 VASCULATURE_DEVELOPMENT 或 BLOOD_VESSEL |
| D8 | 差异基因富集于细胞外基质 | 同上 | GO BP 中上调（FDR<0.25）条目至少一条名称含 EXTRACELLULAR_MATRIX 或 EXTRACELLULAR_STRUCTURE |
| D9 | 差异基因富集于对激素刺激的反应 | 同上 | GO BP 中上调（FDR<0.25）条目至少一条名称含 RESPONSE_TO_ 加 HORMONE、STEROID、GLUCOCORTICOID 或 CORTICOSTEROID |
| D10 | 平均 83.36% 的读段比对到基因组（范围 81.94%–84.34%） | 结果第一节 | 本次 Salmon 比对率的均值在 73%–93% 之间（方法不同，只核对量级） |

不纳入核对的结论：qRT-PCR、蛋白印迹、GWAS 关联（表 2、表 3）、siRNA 敲低功能实验，RNA-seq 数据无法检验；
DAVID 聚类的富集分数不核对，只核对聚类对应的主题。
