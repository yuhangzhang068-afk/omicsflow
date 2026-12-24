# 六类组学的交付当量现状

由 `scripts/parity_report.py` 生成（2026-12-25，提交 cda4ce9）。计数规则与必需层级取自 `docs/parity/floors.json`。计数达标只说明数量和目录齐全，内容是否真实、图注与复现路径是否完整另行验收。

| 组学 | 文件（实际/下限） | 图 | 表 | 缺少的必需层级 | 下限依据 | 结论 |
|---|---|---|---|---|---|---|
| bulk RNA-seq | 1381/2123（65%） | 349/786（44%） | 267/243（110%） | 5.Enrichment/3.Reactome、6.AS、7.SNP | 实测 | 未达标 |
| 16S/扩增子 | 653/2305（28%） | 113/461（25%） | 169/461（37%） | 无 | 实测 | 未达标 |
| 代谢组 | 334/551（61%） | 104/110（95%） | 89/110（81%） | 8.WGCNA | 公式值，未经厂商实物核对 | 未达标 |
| 单细胞转录组 | 355/1602（22%） | 115/320（36%） | 104/320（32%） | 无 | 公式值，未经厂商实物核对 | 未达标 |
| 空间转录组 | 324/752（43%） | 98/150（65%） | 84/150（56%） | 无 | 公式值，未经厂商实物核对 | 未达标 |
| 多组学整合 | 288/394（73%） | 80/78（103%） | 96/78（123%） | 8.WGCNA、9.Advanced | 公式值，未经厂商实物核对 | 未达标 |

## 计数所用交付包

- bulk RNA-seq：`.cache/prof_rna/delivery`（2026-12-25；各层文件数：0.SupFile 64，1.QC 3，2.Mapping 2，3.Quant 105，4.Differential 197，5.Enrichment 430，6.Report 4，8.WGCNA 79，9.Advanced 478）
- 16S/扩增子：`.cache/gate_c0/amplicon_dietswap/run1/delivery`（2026-12-25；各层文件数：0.SupFile 33，01.DataInfo 28，1.QC 3，02.FeatureAnalysis 64，2.Mapping 4，03.TaxonVisual 130，3.Quant 4，04.AlphaDiversity 80，4.Differential 65，05.BetaDiversity 95，5.Enrichment 3，06.StatTest 56，6.Report 6，07.CorrelationAnalysis 56，08.FunctionPrediction 3，8.WGCNA 2，9.Advanced 2）
- 代谢组：`.cache/metabolomics_deep_probe/pkg2`（2026-12-25；各层文件数：0.SupFile 18，1.QC 31，2.Mapping 3，3.Quant 25，4.Differential 159，5.Enrichment 9，6.Report 5，9.Advanced 81）
- 单细胞转录组：`.cache/scrna_deep_probe_multi/pkg`（2026-12-25；各层文件数：01.RawData 2，02.QC 21，03.Normalization_HVG 18，04.Integration 15，05.DimReduction_Clustering 36，06.MarkerGenes 23，07.CellAnnotation 32，08.DifferentialExpression 34，09.Composition 18，10.Enrichment 77，11.Trajectory 3，12.CellCellCommunication 19，98.SupFile 18，99.Report 5）
- 空间转录组：`.cache/spatial_deep_probe_mouse/pkg`（2026-12-25；各层文件数：01.RawData 2，02.QC 33，03.Normalization 26，04.Clustering_SpatialDomains 47，05.SpatiallyVariableGenes 26，06.Neighborhood_CoOccurrence 34，07.Markers_Overlay 52，08.LigandReceptor 17，09.Deconvolution 21，98.SupFile 12，99.Report 5）
- 多组学整合：`.cache/multiomics_deep_probe/pkg`（2026-12-25；各层文件数：0.SupFile 28，1.QC 2，2.Mapping 3，3.Quant 2，4.Differential 51，5.Enrichment 194，6.Report 5）
