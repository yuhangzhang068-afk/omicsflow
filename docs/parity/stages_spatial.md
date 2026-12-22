# spatial 的九段交付设计

依据 P1 附录 B 第二节。下列路径相对交付根目录。按主要阶段登记一次，后续阶段可读取上游文件。每个结果子目录还须有独立六段说明。
工具列列出计划采用的主要实现。安装、许可和真实文件须另验。矩阵入口缺少原始数据时须披露边界，入口 B 仍须独立实跑。

## S1　订单与输入校验

切片、图像与坐标配对、比例尺及资源报告。

计划工具包括 Snakemake。

目录说明见 `98.SupFile/inputs/README.md`。

此段单独验收，不计入分析项当量。

## S2　原始数据质控

测序摘要、图像质量及切片覆盖率。

计划工具包括 Space Ranger、Squidpy。

目录说明见 `01.RawData/README.md`、`02.QC/README.md`。

- [SP01 原始数据与组织图像概览](../readme_templates/spatial/SP01.md)
- [SP23 切片质量与组织覆盖](../readme_templates/spatial/SP23.md)
- [SP26 Space Ranger 质控指标统计](../readme_templates/spatial/SP26.md)
- [SP29 组织图像 QC](../readme_templates/spatial/SP29.md)

## S3　预处理与定量

质控后的空间矩阵、归一化统计及高变基因。

计划工具包括 Space Ranger、SCTransform、Seurat。

目录说明见 `03.Normalization/README.md`。

- [SP03 标准化与 HVG](../readme_templates/spatial/SP03.md)
- [SP30 SCT 标准化](../readme_templates/spatial/SP30.md)
- [SP53 空间数据标准化统计表](../readme_templates/spatial/SP53.md)

## S4　数据级 QC 与探索

逐点质控、切片对齐、降维、聚类与批次比较。

计划工具包括 SpotSweeper、harmony、Scanorama、Squidpy。

目录说明见 `01.RawData/README.md`、`02.QC/README.md`、`04.Clustering_SpatialDomains/README.md`。

- [SP02 Spot 质控](../readme_templates/spatial/SP02.md)
- [SP04 单样本聚类](../readme_templates/spatial/SP04.md)
- [SP06 多样本整合 Harmony](../readme_templates/spatial/SP06.md)
- [SP19 组织形态与切片整合](../readme_templates/spatial/SP19.md)
- [SP25 多切片对齐与整合评估](../readme_templates/spatial/SP25.md)
- [SP27 每 spot 基因数与 UMI 分布](../readme_templates/spatial/SP27.md)
- [SP28 SpotSweeper spot QC](../readme_templates/spatial/SP28.md)
- [SP33 空间聚类可视化](../readme_templates/spatial/SP33.md)
- [SP45 多切片整合 Scanorama](../readme_templates/spatial/SP45.md)
- [SP46 多切片整合 UMAP](../readme_templates/spatial/SP46.md)
- [SP47 空间区域比例统计](../readme_templates/spatial/SP47.md)
- [SP48 空间聚类分辨率扫描](../readme_templates/spatial/SP48.md)

## S5　差异与统计

区域与标志物差异、效应全表、热图和空间叠图。

计划工具包括 Seurat、limma。

目录说明见 `04.Clustering_SpatialDomains/README.md`、`07.Markers_Overlay/README.md`。

- [SP07 差异表达热图](../readme_templates/spatial/SP07.md)
- [SP08 差异基因空间位置分布](../readme_templates/spatial/SP08.md)
- [SP20 Top 基因空间表达图](../readme_templates/spatial/SP20.md)
- [SP36 聚类 marker 鉴定](../readme_templates/spatial/SP36.md)
- [SP40 空间差异表达](../readme_templates/spatial/SP40.md)
- [SP49 图像表达叠加图](../readme_templates/spatial/SP49.md)
- [SP56 空间差异区域分析](../readme_templates/spatial/SP56.md)

## S6　功能与通路

多库富集和基因集活性图表。

计划工具包括 clusterProfiler、ReactomePA、fgsea、GSVA、msigdb。

目录说明见 `07.Markers_Overlay/README.md`、`10.TumorSignature/README.md`。

- [SP09 差异基因富集（GO/Reactome/WikiPathways）](../readme_templates/spatial/SP09.md)
- [SP14 肿瘤特征 GSVA](../readme_templates/spatial/SP14.md)
- [SP41 差异基因 KEGG 富集](../readme_templates/spatial/SP41.md)
- [SP42 差异基因 Reactome 富集](../readme_templates/spatial/SP42.md)

## S7　高阶分析

空间域、注释、轨迹、拷贝数、去卷积及空间变异。

计划工具包括 Banksy、SpaGCN、SingleR、clustermole、monocle2、infercnv、cell2location、RCTD、Tangram、SpatialDE。

目录说明见 `04.Clustering_SpatialDomains/README.md`、`05.SpatiallyVariableGenes/README.md`、`07.Markers_Overlay/README.md`、`09.Deconvolution/README.md`、`10.CNV/README.md`、`11.Trajectory/README.md`。

- [SP05 空间域识别](../readme_templates/spatial/SP05.md)
- [SP10 Spot 定义 SingleR+clustermole](../readme_templates/spatial/SP10.md)
- [SP11 轨迹分析](../readme_templates/spatial/SP11.md)
- [SP13 拷贝数分析](../readme_templates/spatial/SP13.md)
- [SP15 空间去卷积](../readme_templates/spatial/SP15.md)
- [SP16 空间可变基因](../readme_templates/spatial/SP16.md)
- [SP22 组织区域与层次分析](../readme_templates/spatial/SP22.md)
- [SP24 空间自相关统计表](../readme_templates/spatial/SP24.md)
- [SP31 BANKSY 聚类](../readme_templates/spatial/SP31.md)
- [SP32 SpaGCN 聚类](../readme_templates/spatial/SP32.md)
- [SP34 SpatialDE 空间可变基因](../readme_templates/spatial/SP34.md)
- [SP35 Moran's I 空间自相关图](../readme_templates/spatial/SP35.md)
- [SP37 去卷积 cell2location](../readme_templates/spatial/SP37.md)
- [SP38 去卷积 RCTD](../readme_templates/spatial/SP38.md)
- [SP39 去卷积 Tangram](../readme_templates/spatial/SP39.md)
- [SP55 空间自相关图](../readme_templates/spatial/SP55.md)

## S8　整合与关联

邻域、共现、距离、互作和网络。

计划工具包括 Squidpy、CellPhoneDB。

目录说明见 `06.Neighborhood_CoOccurrence/README.md`、`08.LigandReceptor/README.md`。

- [SP12 受配体分析](../readme_templates/spatial/SP12.md)
- [SP17 邻域富集与共定位](../readme_templates/spatial/SP17.md)
- [SP18 空间受配体互作](../readme_templates/spatial/SP18.md)
- [SP21 空间共表达网络](../readme_templates/spatial/SP21.md)
- [SP43 受配体 CellPhoneDB](../readme_templates/spatial/SP43.md)
- [SP44 受配体 COMMOT](../readme_templates/spatial/SP44.md)
- [SP50 空间距离表达衰减](../readme_templates/spatial/SP50.md)
- [SP51 微环境互作评分](../readme_templates/spatial/SP51.md)

## S9　文档与复现

空间结果导出、图像来源、版本、复跑脚本和报告。

计划工具包括 Quarto、Snakemake。

目录说明见 `09.Deconvolution/README.md`、`12.Report/README.md`、`Report/README.md`、`repro/README.md`。

- [SP52 空间分析结果导出表](../readme_templates/spatial/SP52.md)
- [SP54 空间转录组分析报告](../readme_templates/spatial/SP54.md)
