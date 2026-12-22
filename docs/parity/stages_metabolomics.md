# metabolomics 的九段交付设计

依据 P1 附录 B 第二节。下列路径相对交付根目录。按主要阶段登记一次，后续阶段可读取上游文件。每个结果子目录还须有独立六段说明。
工具列列出计划采用的主要实现。安装、许可和真实文件须另验。矩阵入口缺少原始数据时须披露边界，入口 B 仍须独立实跑。

## S1　订单与输入校验

样本与空白、QC 类型、扫描模式、文件配对及资源报告。

计划工具包括 Snakemake。

目录说明见 `0.SupFile/inputs/README.md`。

此段单独验收，不计入分析项当量。

## S2　原始数据质控

原始谱质量、QC 波动和异常批次汇总。

计划工具包括 Spectra、pyOpenMS。

目录说明见 `1.QC/README.md`。

- [ME01 数据预处理与 QC](../readme_templates/metabolomics/ME01.md)
- [ME35 QC 样本 RSD 分布](../readme_templates/metabolomics/ME35.md)

## S3　预处理与定量

峰对齐、注释依据、缺失与定量矩阵。

计划工具包括 xcms、Spectra、MetaboAnnotation。

目录说明见 `1.QC/README.md`、`2.Mapping/README.md`、`3.Quant/README.md`。

- [ME02 物质注释表](../readme_templates/metabolomics/ME02.md)
- [ME03 质量精度与 RT 校正](../readme_templates/metabolomics/ME03.md)
- [ME34 峰表/峰检测与对齐（入口 B）](../readme_templates/metabolomics/ME34.md)
- [ME36 缺失值过滤与填充](../readme_templates/metabolomics/ME36.md)
- [ME37 数据归一化（总和/中位数）](../readme_templates/metabolomics/ME37.md)
- [ME38 数据变换（Log2/Pareto）](../readme_templates/metabolomics/ME38.md)
- [ME40 HMDB 注释表](../readme_templates/metabolomics/ME40.md)
- [ME41 KEGG 注释表](../readme_templates/metabolomics/ME41.md)
- [ME42 LIPID MAPS 注释表](../readme_templates/metabolomics/ME42.md)
- [ME43 MSI 等级统计](../readme_templates/metabolomics/ME43.md)
- [ME56 样本定量表导出](../readme_templates/metabolomics/ME56.md)

## S4　数据级 QC 与探索

PCA、距离、相关性、QC 漂移及分类图。

计划工具包括 ropls、ComplexHeatmap。

目录说明见 `1.QC/README.md`、`3.Quant/README.md`、`4.Differential/README.md`。

- [ME04 样本 PCA](../readme_templates/metabolomics/ME04.md)
- [ME05 样本相关热图](../readme_templates/metabolomics/ME05.md)
- [ME06 代谢物分类饼图](../readme_templates/metabolomics/ME06.md)
- [ME39 QC 样本 PCA](../readme_templates/metabolomics/ME39.md)
- [ME44 PCA 载荷图](../readme_templates/metabolomics/ME44.md)
- [ME50 样本距离聚类树](../readme_templates/metabolomics/ME50.md)
- [ME51 样本间相关性 QC 热图](../readme_templates/metabolomics/ME51.md)
- [ME55 代谢物分类堆积柱状图](../readme_templates/metabolomics/ME55.md)

## S5　差异与统计

全部比较、效应量、校正、监督模型置换和差异图。

计划工具包括 ropls、limma、mixOmics。

目录说明见 `4.Differential/README.md`。

- [ME07 PLS-DA](../readme_templates/metabolomics/ME07.md)
- [ME08 OPLS-DA 与置换检验](../readme_templates/metabolomics/ME08.md)
- [ME09 VIP 表与图](../readme_templates/metabolomics/ME09.md)
- [ME10 差异代谢物火山图](../readme_templates/metabolomics/ME10.md)
- [ME11 火柴杆图](../readme_templates/metabolomics/ME11.md)
- [ME12 箱线图](../readme_templates/metabolomics/ME12.md)
- [ME13 小提琴图](../readme_templates/metabolomics/ME13.md)
- [ME14 差异代谢物表](../readme_templates/metabolomics/ME14.md)
- [ME18 Z-score 图](../readme_templates/metabolomics/ME18.md)
- [ME19 层次聚类热图](../readme_templates/metabolomics/ME19.md)
- [ME32 多组比较 Venn 图](../readme_templates/metabolomics/ME32.md)
- [ME33 总差异代谢聚类热图](../readme_templates/metabolomics/ME33.md)
- [ME45 PLS-DA 置换检验](../readme_templates/metabolomics/ME45.md)
- [ME46 S-plot](../readme_templates/metabolomics/ME46.md)
- [ME47 VIP 条形图](../readme_templates/metabolomics/ME47.md)

## S6　功能与通路

通路富集、代谢集、拓扑图和调控网络。

计划工具包括 MetaboAnalystR、fgsea。

目录说明见 `5.Enrichment/README.md`。

- [ME20 代谢通路富集气泡图](../readme_templates/metabolomics/ME20.md)
- [ME21 通路拓扑分析](../readme_templates/metabolomics/ME21.md)
- [ME22 KEGG 调控网络图](../readme_templates/metabolomics/ME22.md)
- [ME23 GSEA/MSEA 代谢集富集](../readme_templates/metabolomics/ME23.md)
- [ME53 代谢通路变化图](../readme_templates/metabolomics/ME53.md)

## S7　高阶分析

聚类趋势、阶段特异性、模块与互作网络。

计划工具包括 Mfuzz、WGCNA。

目录说明见 `4.Differential/README.md`、`8.WGCNA/README.md`、`9.Advanced/README.md`。

- [ME15 K-Means 聚类](../readme_templates/metabolomics/ME15.md)
- [ME25 阶段特异性代谢物](../readme_templates/metabolomics/ME25.md)
- [ME26 WGCNA 代谢共表达模块](../readme_templates/metabolomics/ME26.md)
- [ME52 差异代谢物趋势聚类](../readme_templates/metabolomics/ME52.md)
- [ME54 代谢物互作网络](../readme_templates/metabolomics/ME54.md)

## S8　整合与关联

跨层关联、共同通路与分类模型验证。

计划工具包括 mixOmics、circlize、randomForest、pROC。

目录说明见 `4.Differential/README.md`、`9.Advanced/README.md`。

- [ME16 相关性分析图](../readme_templates/metabolomics/ME16.md)
- [ME17 和弦图](../readme_templates/metabolomics/ME17.md)
- [ME24 ROC 曲线](../readme_templates/metabolomics/ME24.md)
- [ME27 代谢-转录相关](../readme_templates/metabolomics/ME27.md)
- [ME28 典型相关分析 CCA](../readme_templates/metabolomics/ME28.md)
- [ME29 代谢-微生物相关](../readme_templates/metabolomics/ME29.md)
- [ME30 差异代谢物-基因互作网络](../readme_templates/metabolomics/ME30.md)
- [ME31 共同 pathway 图](../readme_templates/metabolomics/ME31.md)
- [ME48 随机森林分类器](../readme_templates/metabolomics/ME48.md)
- [ME49 随机森林重要性图](../readme_templates/metabolomics/ME49.md)

## S9　文档与复现

峰表参数、软件版本、脚本及分析报告。

计划工具包括 Quarto、Snakemake。

目录说明见 `9.Advanced/README.md`、`Report/README.md`、`repro/README.md`。

- [ME57 代谢组分析报告](../readme_templates/metabolomics/ME57.md)
