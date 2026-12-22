# scrna 的九段交付设计

依据 P1 附录 B 第二节。下列路径相对交付根目录。按主要阶段登记一次，后续阶段可读取上游文件。每个结果子目录还须有独立六段说明。
工具列列出计划采用的主要实现。安装、许可和真实文件须另验。矩阵入口缺少原始数据时须披露边界，入口 B 仍须独立实跑。

## S1　订单与输入校验

样本、文库、供体、分组、条形码冲突及资源报告。

计划工具包括 Snakemake。

目录说明见 `98.SupFile/inputs/README.md`。

此段单独验收，不计入分析项当量。

## S2　原始数据质控

逐文库原始读段质控和汇总，不能用过滤后细胞统计替代。

计划工具包括 FastQC、MultiQC。

目录说明见 `01.RawData/README.md`。

此段单独验收，不计入分析项当量。

## S3　预处理与定量

文库定量统计、校正矩阵、标准化及高变基因。

计划工具包括 STARsolo、SoupX、scanpy。

目录说明见 `02.QC/README.md`、`03.Normalization_HVG/README.md`。

- [SC03 环境 RNA 校正](../readme_templates/scrna/SC03.md)
- [SC04 标准化与高变基因](../readme_templates/scrna/SC04.md)
- [SC34 HVG 散点图](../readme_templates/scrna/SC34.md)

## S4　数据级 QC 与探索

细胞过滤、批次、降维、聚类与参数比较。

计划工具包括 scanpy、scrublet、DoubletFinder、harmony、scVI。

目录说明见 `02.QC/README.md`、`03.Normalization_HVG/README.md`、`04.Integration/README.md`、`05.DimReduction_Clustering/README.md`。

- [SC01 每样本质控](../readme_templates/scrna/SC01.md)
- [SC02 双细胞检测](../readme_templates/scrna/SC02.md)
- [SC05 批次整合 Harmony](../readme_templates/scrna/SC05.md)
- [SC06 批次评估](../readme_templates/scrna/SC06.md)
- [SC07 PCA/UMAP 降维](../readme_templates/scrna/SC07.md)
- [SC08 tSNE 降维](../readme_templates/scrna/SC08.md)
- [SC09 聚类分析](../readme_templates/scrna/SC09.md)
- [SC10 分辨率扫描与 clustree](../readme_templates/scrna/SC10.md)
- [SC30 细胞周期评分](../readme_templates/scrna/SC30.md)
- [SC31 UMAP 按样本着色](../readme_templates/scrna/SC31.md)
- [SC32 UMAP 按分组着色](../readme_templates/scrna/SC32.md)
- [SC33 UMAP 按 cluster 着色](../readme_templates/scrna/SC33.md)
- [SC35 PCA 碎石图](../readme_templates/scrna/SC35.md)
- [SC36 DoubletFinder 双细胞检测](../readme_templates/scrna/SC36.md)
- [SC37 scVI 整合](../readme_templates/scrna/SC37.md)
- [SC55 子聚类](../readme_templates/scrna/SC55.md)
- [SC57 线粒体比例统计](../readme_templates/scrna/SC57.md)
- [SC58 核糖体比例统计](../readme_templates/scrna/SC58.md)
- [SC59 细胞数统计表](../readme_templates/scrna/SC59.md)
- [SC61 整合前后对比图](../readme_templates/scrna/SC61.md)
- [SC63 聚类分辨率评估图](../readme_templates/scrna/SC63.md)

## S5　差异与统计

标志物、组成、以独立样本为单位的差异全表及效应图。

计划工具包括 Seurat、edgeR、scCODA、propeller。

目录说明见 `06.MarkerGenes/README.md`、`08.DifferentialExpression/README.md`、`09.Composition/README.md`。

- [SC12 marker 点图](../readme_templates/scrna/SC12.md)
- [SC13 marker 热图](../readme_templates/scrna/SC13.md)
- [SC14 marker 空间展示 featureplot](../readme_templates/scrna/SC14.md)
- [SC15 差异基因小提琴图](../readme_templates/scrna/SC15.md)
- [SC16 差异基因 UMAP/tSNE 展示](../readme_templates/scrna/SC16.md)
- [SC17 伪批量差异分析](../readme_templates/scrna/SC17.md)
- [SC19 细胞比例分析](../readme_templates/scrna/SC19.md)
- [SC20 细胞比例统计检验](../readme_templates/scrna/SC20.md)
- [SC28 多组比较 Venn](../readme_templates/scrna/SC28.md)
- [SC29 marker 基因表](../readme_templates/scrna/SC29.md)
- [SC44 细胞比例差异 scCODA](../readme_templates/scrna/SC44.md)
- [SC45 细胞比例差异 propeller](../readme_templates/scrna/SC45.md)
- [SC56 子聚类 marker 分析](../readme_templates/scrna/SC56.md)
- [SC60 差异基因表导出](../readme_templates/scrna/SC60.md)
- [SC64 组间 marker 比较热图](../readme_templates/scrna/SC64.md)

## S6　功能与通路

分群富集全表、通路和基因集活性。

计划工具包括 clusterProfiler、fgsea、GSVA、AUCell、UCell。

目录说明见 `10.Enrichment/README.md`。

- [SC18 各 cluster 富集分析](../readme_templates/scrna/SC18.md)
- [SC26 代谢活性评分](../readme_templates/scrna/SC26.md)
- [SC27 AUCell/GSVA 活性评分](../readme_templates/scrna/SC27.md)
- [SC42 各 cluster GO 富集](../readme_templates/scrna/SC42.md)
- [SC43 各 cluster KEGG 富集](../readme_templates/scrna/SC43.md)
- [SC52 AUCell 基因集打分](../readme_templates/scrna/SC52.md)
- [SC53 UCell 基因集打分](../readme_templates/scrna/SC53.md)

## S7　高阶分析

注释、轨迹、调控子、拷贝数及各自适用条件。

计划工具包括 SingleR、CellTypist、scType、pySCENIC、infercnv、monocle3、PAGA、scVelo。

目录说明见 `07.CellAnnotation/README.md`、`10.Enrichment/README.md`、`11.Trajectory/README.md`。

- [SC11 细胞群定义/注释](../readme_templates/scrna/SC11.md)
- [SC21 拟时轨迹分析](../readme_templates/scrna/SC21.md)
- [SC24 pySCENIC 转录因子调控子](../readme_templates/scrna/SC24.md)
- [SC25 inferCNV 拷贝数分析](../readme_templates/scrna/SC25.md)
- [SC38 SingleR 细胞注释](../readme_templates/scrna/SC38.md)
- [SC39 CellTypist 细胞注释](../readme_templates/scrna/SC39.md)
- [SC40 scType 细胞注释](../readme_templates/scrna/SC40.md)
- [SC41 注释结果 UMAP 标注](../readme_templates/scrna/SC41.md)
- [SC46 拟时序 Monocle3](../readme_templates/scrna/SC46.md)
- [SC47 拟时序 PAGA](../readme_templates/scrna/SC47.md)
- [SC48 RNA velocity scVelo](../readme_templates/scrna/SC48.md)
- [SC54 pySCENIC RSS 打分](../readme_templates/scrna/SC54.md)

## S8　整合与关联

细胞群间互作、受配体表与网络。

计划工具包括 CellPhoneDB、liana、CellChat、nichenetr。

目录说明见 `12.CellCellCommunication/README.md`。

- [SC22 细胞通讯 CellPhoneDB](../readme_templates/scrna/SC22.md)
- [SC23 受配体互作表](../readme_templates/scrna/SC23.md)
- [SC49 细胞通讯 LIANA](../readme_templates/scrna/SC49.md)
- [SC50 细胞通讯 CellChat](../readme_templates/scrna/SC50.md)
- [SC51 细胞通讯 NicheNet](../readme_templates/scrna/SC51.md)

## S9　文档与复现

供体设计、参考库、版本、脚本与报告。

计划工具包括 Quarto、Snakemake。

目录说明见 `10.Enrichment/README.md`、`Report/README.md`、`repro/README.md`。

- [SC62 单细胞分析报告](../readme_templates/scrna/SC62.md)
