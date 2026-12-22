# multi_omics 的九段交付设计

依据 P1 附录 B 第二节。下列路径相对交付根目录。按主要阶段登记一次，后续阶段可读取上游文件。每个结果子目录还须有独立六段说明。
工具列列出计划采用的主要实现。安装、许可和真实文件须另验。矩阵入口缺少原始数据时须披露边界，入口 B 仍须独立实跑。

## S1　订单与输入校验

多表身份映射、重复数、缺失配对、资源和输入哈希。

计划工具包括 Snakemake。

目录说明见 `1.QC/README.md`。

- [OM31 多组学元数据整合](../readme_templates/multi_omics/OM31.md)

## S2　原始数据质控

各父流程原始数据质控及汇总清单，按来源追溯。

计划工具包括 MultiQC、Spectra。

目录说明见 `0.SupFile/source_qc/README.md`。

此段单独验收，不计入分析项当量。

## S3　预处理与定量

逐组学定量出处、对齐矩阵、样本损失清单。

计划工具包括 TreeSummarizedExperiment、mixOmics。

目录说明见 `1.QC/README.md`。

- [OM30 多组学数据合并](../readme_templates/multi_omics/OM30.md)

## S4　数据级 QC 与探索

标准化前后、批次、样本聚类、离群与降维图。

计划工具包括 sva、harmony、MOFA2。

目录说明见 `1.QC/README.md`、`9.Advanced/README.md`。

- [OM01 整合 QC](../readme_templates/multi_omics/OM01.md)
- [OM14 组学间样本聚类](../readme_templates/multi_omics/OM14.md)
- [OM21 多组学样本聚类树](../readme_templates/multi_omics/OM21.md)
- [OM22 多组学降维 UMAP](../readme_templates/multi_omics/OM22.md)
- [OM29 多组学批次校正](../readme_templates/multi_omics/OM29.md)

## S5　差异与统计

各层效应、校正、共享差异与方向一致性。

计划工具包括 limma、DESeq2。

目录说明见 `4.Differential/README.md`。

- [OM23 组学间共享差异特征](../readme_templates/multi_omics/OM23.md)
- [OM33 组学间共享差异 Venn](../readme_templates/multi_omics/OM33.md)

## S6　功能与通路

共同通路、跨层富集及互作网络。

计划工具包括 clusterProfiler、fgsea、ReactomePA。

目录说明见 `5.Enrichment/README.md`。

- [OM07 差异基因-差异代谢物互作网络](../readme_templates/multi_omics/OM07.md)
- [OM08 共同 pathway 图](../readme_templates/multi_omics/OM08.md)
- [OM20 跨组学通路富集](../readme_templates/multi_omics/OM20.md)

## S7　高阶分析

多块模型、潜因子、模块、共识聚类及分型。

计划工具包括 mixOmics、OmicsPLS、MOFA2、WGCNA、SNFtool。

目录说明见 `4.Differential/README.md`、`8.WGCNA/README.md`、`9.Advanced/README.md`。

- [OM04 典型相关分析 CCA](../readme_templates/multi_omics/OM04.md)
- [OM05 O2PLS 整合](../readme_templates/multi_omics/OM05.md)
- [OM09 WGCNA 多组学模块](../readme_templates/multi_omics/OM09.md)
- [OM10 MOFA2 因子分析](../readme_templates/multi_omics/OM10.md)
- [OM11 mixOmics DIABLO 整合](../readme_templates/multi_omics/OM11.md)
- [OM12 共识聚类](../readme_templates/multi_omics/OM12.md)
- [OM13 跨组学评分](../readme_templates/multi_omics/OM13.md)
- [OM32 分子分型](../readme_templates/multi_omics/OM32.md)

## S8　整合与关联

两两关联、网络、特征权重和样本外验证。

计划工具包括 mixOmics、Cytoscape、glmnet、pROC。

目录说明见 `3.Quant/README.md`、`9.Advanced/README.md`。

- [OM02 转录-代谢相关](../readme_templates/multi_omics/OM02.md)
- [OM03 转录-蛋白相关](../readme_templates/multi_omics/OM03.md)
- [OM06 代谢-微生物关联](../readme_templates/multi_omics/OM06.md)
- [OM15 组学间相关热图](../readme_templates/multi_omics/OM15.md)
- [OM17 转录-代谢九象限图](../readme_templates/multi_omics/OM17.md)
- [OM18 差异基因-差异代谢物相关性热图](../readme_templates/multi_omics/OM18.md)
- [OM19 多组学网络可视化](../readme_templates/multi_omics/OM19.md)
- [OM24 多组学特征重要性](../readme_templates/multi_omics/OM24.md)
- [OM25 多组学预测模型](../readme_templates/multi_omics/OM25.md)
- [OM26 多组学 ROC](../readme_templates/multi_omics/OM26.md)
- [OM27 多组学相关性矩阵](../readme_templates/multi_omics/OM27.md)
- [OM28 跨组学相关性网络](../readme_templates/multi_omics/OM28.md)

## S9　文档与复现

数据血缘、仪表盘、版本、导出与复跑脚本。

计划工具包括 Quarto、Snakemake。

目录说明见 `9.Advanced/README.md`、`Report/README.md`、`repro/README.md`。

- [OM16 整合报告与 QC](../readme_templates/multi_omics/OM16.md)
- [OM34 多组学整合仪表盘](../readme_templates/multi_omics/OM34.md)
- [OM35 多组学结果导出表](../readme_templates/multi_omics/OM35.md)
- [OM36 多组学分析报告](../readme_templates/multi_omics/OM36.md)
