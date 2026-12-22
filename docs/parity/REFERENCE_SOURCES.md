# 公开展示项目与本地交付缺口

按附录 A 的四个原始链接及页面顺序逐项核对。单细胞页的差异基因总标题下分两张图，按两项计。项目名称采用本仓库术语。标题散列、两个图形格式的文件散列及历史方法见 [核对记录](vendor_evidence.json)。

历史列只表示同主题文件的真实路径，未确认算法、实验设计、档案或四维展开等价。两个代谢页面共用的旧图只定位一次实物，不能据此认定完成了两种检测。空间小鼠脑不能验证肿瘤适用性。所有行均待正式交付复验。

重采集需备妥下列公开演示历史目录，执行 `python -m scripts.vendor_plan --refresh --write`。只核对登记和报告一致性用 `python -m scripts.vendor_plan`。

## [10X 单细胞](https://cn.novogene.com/novo/10xdxbzlz_jgzs_210.html) · 9 项

历史根目录为 `.cache/gate/sc_pbmc3k/run1/delivery/`。

|序号|注册项|规划层级|历史 PNG，配套 PDF 见记录|
|---|---|---|---|
|1|SC07 PCA/UMAP 降维、SC33 UMAP 按 cluster 着色|05.DimReduction_Clustering|`05.DimReduction_Clustering/deep/figures/umap_by_cluster.png`|
|2|SC08 tSNE 降维|05.DimReduction_Clustering|`05.DimReduction_Clustering/deep/figures/tsne_by_cluster.png`|
|3|SC15 差异基因小提琴图|06.MarkerGenes|`06.MarkerGenes/deep/figures/markers_violin_top.png`|
|4|SC14 marker 空间展示 featureplot、SC16 差异基因 UMAP/tSNE 展示|06.MarkerGenes|未绑定|
|5|SC11 细胞群定义/注释、SC41 注释结果 UMAP 标注|07.CellAnnotation|`05.DimReduction_Clustering/deep/figures/umap_by_celltype.png`|
|6|SC21 拟时轨迹分析、SC46 拟时序 Monocle3、SC47 拟时序 PAGA|11.Trajectory|`11.Trajectory/deep/figures/pseudotime_umap.png`|
|7|SC22 细胞通讯 CellPhoneDB|12.CellCellCommunication|`12.CellCellCommunication/deep/figures/ccc_network_graph.png`|
|8|SC24 pySCENIC 转录因子调控子、SC52 AUCell 基因集打分、SC54 pySCENIC RSS 打分|10.Enrichment|未绑定|
|9|SC23 受配体互作表|12.CellCellCommunication|`12.CellCellCommunication/deep/figures/ccc_top_pairs_dotplot.png`|

## [Visium FFPE](https://cn.novogene.com/novo/10xvisiumffpe_jgzs_380.html) · 10 项

历史根目录为 `.cache/gate/sp_mouse_brain/run1/delivery/`。

|序号|注册项|规划层级|历史 PNG，配套 PDF 见记录|
|---|---|---|---|
|1|SP04 单样本聚类、SP06 多样本整合 Harmony、SP33 空间聚类可视化|04.Clustering_SpatialDomains|`04.Clustering_SpatialDomains/deep/figures/domain_spatial_map_a.png`|
|2|SP03 标准化与 HVG、SP30 SCT 标准化|03.Normalization|`03.Normalization/deep/figures/norm_hvg_rank_curve.png`|
|3|SP07 差异表达热图|07.Markers_Overlay|`07.Markers_Overlay/deep/figures/marker_domain_heatmap.png`|
|4|SP08 差异基因空间位置分布、SP49 图像表达叠加图|07.Markers_Overlay|`07.Markers_Overlay/deep/figures/marker_top_spatial_grid.png`|
|5|SP09 差异基因富集（GO/Reactome/WikiPathways）、SP41 差异基因 KEGG 富集、SP42 差异基因 Reactome 富集|07.Markers_Overlay|未绑定|
|6|SP10 Spot 定义 SingleR+clustermole|07.Markers_Overlay|`07.Markers_Overlay/deep/figures/spot_annotation_map.png`|
|7|SP11 轨迹分析|11.Trajectory|`04.Clustering_SpatialDomains/deep/figures/trajectory_spatial_map.png`|
|8|SP12 受配体分析、SP43 受配体 CellPhoneDB|08.LigandReceptor|`08.LigandReceptor/deep/figures/lr_dotplot_domains.png`|
|9|SP13 拷贝数分析|10.CNV|`07.Markers_Overlay/deep/figures/cnv_window_heatmap.png`|
|10|SP14 肿瘤特征 GSVA|10.TumorSignature|`07.Markers_Overlay/deep/figures/tumor_signature_spatial_grid.png`|

## [非靶向代谢组](https://cn.novogene.com/novo/fbxdx_jgzs_271.html) · 23 项

历史根目录为 `.cache/gate/metabolomics_nutrimouse/run1/delivery/`。

|序号|注册项|规划层级|历史 PNG，配套 PDF 见记录|
|---|---|---|---|
|1|ME06 代谢物分类饼图|3.Quant|未绑定|
|2|ME04 样本 PCA|3.Quant|`4.Differential/deep/figures/pca_scores_2d.png`|
|3|ME07 PLS-DA|4.Differential|`4.Differential/deep/figures/plsda_scores_2d.png`|
|4|ME10 差异代谢物火山图|4.Differential|`4.Differential/deep/figures/volcano_q_vip.png`|
|5|ME11 火柴杆图|4.Differential|未绑定|
|6|ME12 箱线图|4.Differential|`4.Differential/deep/figures/boxplot_top12.png`|
|7|ME13 小提琴图|4.Differential|`4.Differential/deep/figures/violin_top10.png`|
|8|ME15 K-Means 聚类|4.Differential|`9.Advanced/metabolomics/figures/kmeans_centers_k3.png`|
|9|ME16 相关性分析图|4.Differential|`9.Advanced/metabolomics/figures/correlation_pearson_heatmap.png`|
|10|ME17 和弦图|4.Differential|`9.Advanced/metabolomics/figures/correlation_chord.png`|
|11|ME18 Z-score 图|4.Differential|未绑定|
|12|ME19 层次聚类热图|4.Differential|`4.Differential/deep/figures/heatmap_all.png`|
|13|ME20 代谢通路富集气泡图|5.Enrichment|未绑定|
|14|ME22 KEGG 调控网络图|5.Enrichment|未绑定|
|15|ME23 GSEA/MSEA 代谢集富集|5.Enrichment|未绑定|
|16|ME24 ROC 曲线|4.Differential|`9.Advanced/metabolomics/figures/roc_curves.png`|
|17|ME25 阶段特异性代谢物|9.Advanced|`9.Advanced/metabolomics/figures/stage_specific_heatmap.png`|
|18|ME26 WGCNA 代谢共表达模块|8.WGCNA|未绑定|
|19|ME27 代谢-转录相关|9.Advanced|未绑定|
|20|ME28 典型相关分析 CCA|9.Advanced|未绑定|
|21|ME29 代谢-微生物相关|9.Advanced|未绑定|
|22|ME30 差异代谢物-基因互作网络|9.Advanced|未绑定|
|23|ME31 共同 pathway 图|9.Advanced|未绑定|

## [类靶向代谢组](https://www.novogene.cn/novo/lbxdx_jgzs_274.html) · 19 项

历史根目录为 `.cache/gate/metabolomics_nutrimouse/run1/delivery/`。

|序号|注册项|规划层级|历史 PNG，配套 PDF 见记录|
|---|---|---|---|
|1|ME06 代谢物分类饼图|3.Quant|未绑定|
|2|ME40 HMDB 注释表|2.Mapping|未绑定|
|3|ME04 样本 PCA|3.Quant|`4.Differential/deep/figures/pca_scores_2d.png`|
|4|ME07 PLS-DA|4.Differential|`4.Differential/deep/figures/plsda_scores_2d.png`|
|5|ME10 差异代谢物火山图|4.Differential|`4.Differential/deep/figures/volcano_q_vip.png`|
|6|ME11 火柴杆图|4.Differential|未绑定|
|7|ME32 多组比较 Venn 图|4.Differential|未绑定|
|8|ME12 箱线图|4.Differential|`4.Differential/deep/figures/boxplot_top12.png`|
|9|ME13 小提琴图|4.Differential|`4.Differential/deep/figures/violin_top10.png`|
|10|ME33 总差异代谢聚类热图|4.Differential|`4.Differential/deep/figures/heatmap_significant.png`|
|11|ME19 层次聚类热图|4.Differential|`4.Differential/deep/figures/heatmap_all.png`|
|12|ME15 K-Means 聚类|4.Differential|`9.Advanced/metabolomics/figures/kmeans_centers_k3.png`|
|13|ME16 相关性分析图|4.Differential|`9.Advanced/metabolomics/figures/correlation_pearson_heatmap.png`|
|14|ME17 和弦图|4.Differential|`9.Advanced/metabolomics/figures/correlation_chord.png`|
|15|ME18 Z-score 图|4.Differential|未绑定|
|16|ME20 代谢通路富集气泡图|5.Enrichment|未绑定|
|17|ME22 KEGG 调控网络图|5.Enrichment|未绑定|
|18|ME23 GSEA/MSEA 代谢集富集|5.Enrichment|未绑定|
|19|ME24 ROC 曲线|4.Differential|`9.Advanced/metabolomics/figures/roc_curves.png`|
