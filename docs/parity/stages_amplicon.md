# amplicon 的九段交付设计

依据 P1 附录 B 第二节。下列路径相对交付根目录。按主要阶段登记一次，后续阶段可读取上游文件。每个结果子目录还须有独立六段说明。
工具列列出计划采用的主要实现。安装、许可和真实文件须另验。矩阵入口缺少原始数据时须披露边界，入口 B 仍须独立实跑。

## S1　订单与输入校验

样本 ID、配对、重复、资源与校验和清单。

计划工具包括 Snakemake。

目录说明见 `01.DataInfo/README.md`。

- [AM02 样本信息表](../readme_templates/amplicon/AM02.md)

## S2　原始数据质控

逐样本接头、读长、深度与汇总报告。

计划工具包括 FastQC、cutadapt、MultiQC。

目录说明见 `01.DataInfo/README.md`。

- [AM01 测序数据质控统计](../readme_templates/amplicon/AM01.md)
- [AM03 序列长度分布](../readme_templates/amplicon/AM03.md)
- [AM86 测序深度与文库大小分布](../readme_templates/amplicon/AM86.md)

## S3　预处理与定量

去噪统计、特征表、分类注释、树和标准化记录。

计划工具包括 dada2、VSEARCH、MAFFT、phyloseq。

目录说明见 `01.DataInfo/README.md`、`02.FeatureAnalysis/README.md`。

- [AM04 ASV 特征表](../readme_templates/amplicon/AM04.md)
- [AM05 ASV 去噪统计](../readme_templates/amplicon/AM05.md)
- [AM06 ASV 分类注释表](../readme_templates/amplicon/AM06.md)
- [AM07 系统发育树构建](../readme_templates/amplicon/AM07.md)
- [AM08 OTU 聚类表](../readme_templates/amplicon/AM08.md)
- [AM09 物种注释评估](../readme_templates/amplicon/AM09.md)
- [AM87 抽平与稀释标准化](../readme_templates/amplicon/AM87.md)

## S4　数据级 QC 与探索

物种组成、稀疏度、丰富度、样本距离与排序图。

计划工具包括 phyloseq、vegan、ape。

目录说明见 `01.DataInfo/README.md`、`03.TaxonVisual/README.md`、`04.AlphaDiversity/README.md`、`05.BetaDiversity/README.md`、`07.CorrelationAnalysis/README.md`。

- [AM10 界水平物种组成](../readme_templates/amplicon/AM10.md)
- [AM11 门水平物种组成](../readme_templates/amplicon/AM11.md)
- [AM12 纲水平物种组成](../readme_templates/amplicon/AM12.md)
- [AM13 目水平物种组成](../readme_templates/amplicon/AM13.md)
- [AM14 科水平物种组成](../readme_templates/amplicon/AM14.md)
- [AM15 属水平物种组成](../readme_templates/amplicon/AM15.md)
- [AM16 种水平物种组成](../readme_templates/amplicon/AM16.md)
- [AM17 物种组成热图](../readme_templates/amplicon/AM17.md)
- [AM18 Krona 物种可视化](../readme_templates/amplicon/AM18.md)
- [AM19 Top 物种丰度图](../readme_templates/amplicon/AM19.md)
- [AM20 属水平相对丰度柱状图](../readme_templates/amplicon/AM20.md)
- [AM21 Alpha 多样性指数表](../readme_templates/amplicon/AM21.md)
- [AM22 Chao1 指数](../readme_templates/amplicon/AM22.md)
- [AM23 Simpson 指数](../readme_templates/amplicon/AM23.md)
- [AM24 Shannon 指数](../readme_templates/amplicon/AM24.md)
- [AM25 Observed features 指数](../readme_templates/amplicon/AM25.md)
- [AM26 Pielou 均匀度](../readme_templates/amplicon/AM26.md)
- [AM27 Dominance 指数](../readme_templates/amplicon/AM27.md)
- [AM28 Goods coverage](../readme_templates/amplicon/AM28.md)
- [AM29 稀释曲线](../readme_templates/amplicon/AM29.md)
- [AM30 等级丰度曲线](../readme_templates/amplicon/AM30.md)
- [AM32 Beta 距离矩阵](../readme_templates/amplicon/AM32.md)
- [AM33 PCoA Bray-Curtis](../readme_templates/amplicon/AM33.md)
- [AM34 PCoA weighted UniFrac](../readme_templates/amplicon/AM34.md)
- [AM35 PCoA unweighted UniFrac](../readme_templates/amplicon/AM35.md)
- [AM36 PCoA Jaccard](../readme_templates/amplicon/AM36.md)
- [AM37 NMDS 排序](../readme_templates/amplicon/AM37.md)
- [AM38 DCA 排序](../readme_templates/amplicon/AM38.md)
- [AM39 UPGMA 聚类树](../readme_templates/amplicon/AM39.md)
- [AM40 距离热图](../readme_templates/amplicon/AM40.md)
- [AM65 样本聚类树](../readme_templates/amplicon/AM65.md)
- [AM88 物种丰度稀疏度分布](../readme_templates/amplicon/AM88.md)

## S5　差异与统计

多样性检验、差异丰度效应及校正结果、集合图。

计划工具包括 vegan、ANCOMBC、Maaslin2、lefser、ALDEx2。

目录说明见 `04.AlphaDiversity/README.md`、`06.StatTest/README.md`。

- [AM31 Alpha 组间差异检验](../readme_templates/amplicon/AM31.md)
- [AM41 PERMANOVA](../readme_templates/amplicon/AM41.md)
- [AM42 PERMDISP](../readme_templates/amplicon/AM42.md)
- [AM43 ANOSIM](../readme_templates/amplicon/AM43.md)
- [AM44 MRPP](../readme_templates/amplicon/AM44.md)
- [AM45 ANCOM-BC2 差异丰度](../readme_templates/amplicon/AM45.md)
- [AM46 MaAsLin2 差异丰度](../readme_templates/amplicon/AM46.md)
- [AM47 LEfSe 差异物种](../readme_templates/amplicon/AM47.md)
- [AM48 DESeq2 差异丰度](../readme_templates/amplicon/AM48.md)
- [AM49 Metastat 差异分析](../readme_templates/amplicon/AM49.md)
- [AM50 ALDEx2 差异丰度](../readme_templates/amplicon/AM50.md)
- [AM51 多方法差异丰度共识](../readme_templates/amplicon/AM51.md)
- [AM52 差异物种箱线图](../readme_templates/amplicon/AM52.md)
- [AM53 差异物种 Venn/UpSet](../readme_templates/amplicon/AM53.md)
- [AM57 群落结构比较](../readme_templates/amplicon/AM57.md)
- [AM83 组间共有特有 OTU Venn 图](../readme_templates/amplicon/AM83.md)
- [AM84 组间共有特有 OTU UpSet 图](../readme_templates/amplicon/AM84.md)

## S6　功能与通路

分库功能预测、通路注释及差异检验，标注预测限制。

计划工具包括 PICRUSt2、FAPROTAX、BugBase。

目录说明见 `08.FunctionPrediction/README.md`。

- [AM67 PICRUSt2 KO 表](../readme_templates/amplicon/AM67.md)
- [AM68 PICRUSt2 KO 柱状图](../readme_templates/amplicon/AM68.md)
- [AM69 PICRUSt2 KO 热图](../readme_templates/amplicon/AM69.md)
- [AM70 PICRUSt2 KO PCA](../readme_templates/amplicon/AM70.md)
- [AM71 PICRUSt2 EC 表](../readme_templates/amplicon/AM71.md)
- [AM72 PICRUSt2 MetaCyc 表](../readme_templates/amplicon/AM72.md)
- [AM73 FAPROTAX 功能表](../readme_templates/amplicon/AM73.md)
- [AM74 FAPROTAX 功能柱状图](../readme_templates/amplicon/AM74.md)
- [AM75 KEGG 通路预测图](../readme_templates/amplicon/AM75.md)
- [AM76 功能差异检验](../readme_templates/amplicon/AM76.md)
- [AM77 PICRUSt2 COG 表](../readme_templates/amplicon/AM77.md)
- [AM78 PICRUSt2 PFAM 表](../readme_templates/amplicon/AM78.md)
- [AM79 PICRUSt2 TIGRFAM 表](../readme_templates/amplicon/AM79.md)
- [AM80 BugBase 表型预测](../readme_templates/amplicon/AM80.md)

## S7　高阶分析

核心类群、样本选择、共现网络和拓扑表。

计划工具包括 microeco、MicroPITA、SpiecEasi、SparCC。

目录说明见 `06.StatTest/README.md`、`07.CorrelationAnalysis/README.md`。

- [AM56 核心菌群分析](../readme_templates/amplicon/AM56.md)
- [AM58 物种共现网络](../readme_templates/amplicon/AM58.md)
- [AM59 网络拓扑参数表](../readme_templates/amplicon/AM59.md)
- [AM64 MicroPITA 代表性样本](../readme_templates/amplicon/AM64.md)
- [AM81 SparCC 共现网络](../readme_templates/amplicon/AM81.md)
- [AM82 SPIEC-EASI 网络](../readme_templates/amplicon/AM82.md)

## S8　整合与关联

环境关联、约束排序、分类与验证记录。

计划工具包括 vegan、randomForest、pROC。

目录说明见 `06.StatTest/README.md`、`07.CorrelationAnalysis/README.md`。

- [AM54 随机森林标志物](../readme_templates/amplicon/AM54.md)
- [AM55 ROC 曲线](../readme_templates/amplicon/AM55.md)
- [AM60 环境因子 Mantel 检验](../readme_templates/amplicon/AM60.md)
- [AM61 RDA 分析](../readme_templates/amplicon/AM61.md)
- [AM62 CCA 分析](../readme_templates/amplicon/AM62.md)
- [AM63 物种相关性热图](../readme_templates/amplicon/AM63.md)
- [AM66 物种-样本关联网络](../readme_templates/amplicon/AM66.md)
- [AM85 环境因子相关性热图](../readme_templates/amplicon/AM85.md)

## S9　文档与复现

各层级说明、数据库版本、校验和、复跑脚本和报告。

计划工具包括 Quarto、Nextflow。

目录说明见 `Report/README.md`、`repro/README.md`。

此段单独验收，不计入分析项当量。
