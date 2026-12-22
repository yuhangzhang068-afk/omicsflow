# rnaseq 的九段交付设计

依据 P1 附录 B 第二节。下列路径相对交付根目录。按主要阶段登记一次，后续阶段可读取上游文件。每个结果子目录还须有独立六段说明。
工具列列出计划采用的主要实现。安装、许可和真实文件须另验。矩阵入口缺少原始数据时须披露边界，入口 B 仍须独立实跑。

## S1　订单与输入校验

原始文件校验和、样本配对、重复数、对比可估性与资源报告。

计划工具包括 Snakemake。

目录说明见 `0.SupFile/inputs/README.md`。

此段单独验收，不计入分析项当量。

## S2　原始数据质控

逐样本读段、过滤与汇总报告。

计划工具包括 fastp、FastQC、MultiQC。

目录说明见 `1.QC/README.md`。

- [RN01 原始测序质控](../readme_templates/rnaseq/RN01.md)
- [RN02 接头与过滤统计](../readme_templates/rnaseq/RN02.md)
- [RN03 MultiQC 汇总](../readme_templates/rnaseq/RN03.md)
- [RN04 测序统计表](../readme_templates/rnaseq/RN04.md)

## S3　预处理与定量

比对统计、区域分布及计数矩阵。

计划工具包括 STAR、SAMtools、featureCounts。

目录说明见 `2.Mapping/README.md`、`3.Quant/README.md`。

- [RN05 比对率与区域分布](../readme_templates/rnaseq/RN05.md)
- [RN06 比对统计表](../readme_templates/rnaseq/RN06.md)
- [RN07 基因组区域分布图](../readme_templates/rnaseq/RN07.md)
- [RN08 基因计数矩阵](../readme_templates/rnaseq/RN08.md)

## S4　数据级 QC 与探索

相关矩阵、表达分布、降维和异常样本记录。

计划工具包括 DESeq2、ggplot2。

目录说明见 `3.Quant/README.md`。

- [RN09 样本相关性](../readme_templates/rnaseq/RN09.md)
- [RN10 表达分布](../readme_templates/rnaseq/RN10.md)
- [RN11 共表达 Venn](../readme_templates/rnaseq/RN11.md)

## S5　差异与统计

逐比较的效应量、调整后显著性、火山图及热图。

计划工具包括 DESeq2、edgeR、limma。

目录说明见 `4.Differential/README.md`。

- [RN12 差异基因表与火山图](../readme_templates/rnaseq/RN12.md)
- [RN13 差异基因热图与聚类](../readme_templates/rnaseq/RN13.md)
- [RN14 差异基因 Venn/UpSet](../readme_templates/rnaseq/RN14.md)
- [RN15 差异基因注释](../readme_templates/rnaseq/RN15.md)

## S6　功能与通路

多库富集全表、排序集、逐通路图和网络。

计划工具包括 clusterProfiler、ReactomePA、fgsea。

目录说明见 `5.Enrichment/README.md`。

- [RN16 GO ORA](../readme_templates/rnaseq/RN16.md)
- [RN17 GO GSEA](../readme_templates/rnaseq/RN17.md)
- [RN18 Reactome ORA](../readme_templates/rnaseq/RN18.md)
- [RN19 Reactome GSEA](../readme_templates/rnaseq/RN19.md)
- [RN20 WikiPathways 逐通路产出（KEGG 开放替代）](../readme_templates/rnaseq/RN20.md)
- [RN21 PPI 网络](../readme_templates/rnaseq/RN21.md)

## S7　高阶分析

通路与转录因子活性、浸润估计、剪接、变异和共表达模块。

计划工具包括 GSVA、decoupleR、rMATS、bcftools、WGCNA。

目录说明见 `6.AS/README.md`、`7.SNP/README.md`、`8.WGCNA/README.md`、`9.Advanced/README.md`。

- [RN22 通路活性 GSVA](../readme_templates/rnaseq/RN22.md)
- [RN23 转录因子活性](../readme_templates/rnaseq/RN23.md)
- [RN24 免疫浸润](../readme_templates/rnaseq/RN24.md)
- [RN27 差异可变剪切表与图](../readme_templates/rnaseq/RN27.md)
- [RN28 剪接事件作图](../readme_templates/rnaseq/RN28.md)
- [RN29 变异检测表](../readme_templates/rnaseq/RN29.md)
- [RN30 变异统计图](../readme_templates/rnaseq/RN30.md)
- [RN31 软阈值选择](../readme_templates/rnaseq/RN31.md)
- [RN32 模块划分](../readme_templates/rnaseq/RN32.md)
- [RN33 模块特征与性状关联](../readme_templates/rnaseq/RN33.md)
- [RN34 调控网络文件](../readme_templates/rnaseq/RN34.md)

## S8　整合与关联

性状关联、跨组学配对表与分层验证记录。

计划工具包括 glmnet、mixOmics、pROC。

目录说明见 `9.Advanced/README.md`。

- [RN25 临床关联](../readme_templates/rnaseq/RN25.md)
- [RN26 机器学习标志物](../readme_templates/rnaseq/RN26.md)
- [RN35 多组学整合](../readme_templates/rnaseq/RN35.md)

## S9　文档与复现

版本、参数、校验和、复跑脚本和报告。

计划工具包括 Quarto、Nextflow。

目录说明见 `Report/README.md`、`repro/README.md`。

此段单独验收，不计入分析项当量。
