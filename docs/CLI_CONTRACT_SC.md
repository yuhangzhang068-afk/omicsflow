# 单细胞 / 空间转录组 CLI 与产物契约（T7）

> 写入时间：2026-12-17，供单细胞引擎、空间引擎、Web 工作台与验收测试共用。
> 该契约是 T7 的最小接口；实现可在不破坏字段语义的前提下增加字段。

## 1. 单细胞（`scrna`）

```bash
omicsflow scrna \
  --input <10x_mtx_dir | matrix.h5 | sample.h5ad> \
  --observations <samples.tsv | optional for h5ad with obs> \
  --out <delivery_dir> \
  [--name <project_name>] \
  [--group-column <col>] [--sample-column <col>] [--batch-column <col>] \
  [--reference <group>] [--target <group>] \
  [--seed 123] [--subsample <N>] \
  [--organism human|mouse] [--skip-export-html]
```

- 当输入为 10x mtx 目录时，必须含 `matrix.mtx(.gz)`、`features.tsv(.gz)` 或 `genes.tsv`、`barcodes.tsv(.gz)`；`--observations` 为样本表（至少 `sample` 与分组列），多条件时用 `--group-column`、`--batch-column`、`--sample-column` 指定。
- 当输入为 `.h5ad` 且未给 `--observations` 时，从 `adata.obs` 自动发现样本/分组候选列；无法发现时给出 `E_SCRNA_DESIGN` 可读错误。
- `--subsample N` 在 QC 前按固定种子抽 N 个细胞（报告实际抽样数）；用于超预算数据。

### 输出（`<out>` 根目录即交付包）

必需文件：

- `delivery.json`：`{"modality":"scrna","name":..., "levels":[...], "files":[...], "compat_aliases":{...}}`
- `figures/figures_manifest.json`：`[{"id","path","title_zh","title_en","caption_zh","caption_en","how_to_read_zh","how_to_read_en","type"}]`
- `report.html`（同内容复制/链接到 `99.Report/report.html`），包含「数据与分析流程」章节与内嵌图
- `summary.json`、`qc.json`、`run_manifest.json`
- `99.Report/methods_zh.md`、`99.Report/methods_en.md`、`99.Report/figures.html`
- 编号目录（每个含 `README.md`）：
  `01.RawData/`、`02.QC/`、`03.Normalization_HVG/`、`04.Integration/`（仅有整合步骤时创建或写说明）、`05.DimReduction_Clustering/`、`06.MarkerGenes/`、`07.CellAnnotation/`、`08.DifferentialExpression/`、`09.Composition/`、`10.Enrichment/`（有结果时）、可选 `11.Trajectory/`、`12.CellCellCommunication/`
- `98.SupFile/`：`crosscheck_pack/`（≥24 条 claim）、`engine_reference.json`、`software_versions.json`、`params.json`
- `00.ReadMe.html`、`MD5.txt`、`result_tree.html`

核心表（供 gate / crosscheck 读取，表名固定）：

- `05.DimReduction_Clustering/clusters.tsv`：`cell,barcode,sample,cluster,leiden_resolution,umap_1,umap_2`
- `06.MarkerGenes/markers.tsv`：`cluster,gene,score,logfoldchange,pvalue,padj`
- `07.CellAnnotation/cell_types.tsv`：`cell,cluster,cell_type,confidence,method,notes`
- `08.DifferentialExpression/pseudobulk_de.tsv`：`cell_type,gene,log2FoldChange,pvalue,padj,direction,contrast`
- `09.Composition/composition.tsv`：`sample,group,cell_type,n_cells,proportion`
- `qc.json`：含 `n_cells_raw`,`n_cells_filtered`,`n_genes_raw`,`n_genes_filtered`,`mad_thresholds`,`doublet_count`,`doublet_rate`,`warnings`（代码 + 中英文本）。

## 2. 空间转录组（`spatial`）

```bash
omicsflow spatial \
  --input <visium_outs_dir | sample.h5ad | spatial_dir> \
  --out <delivery_dir> \
  [--name <project_name>] \
  [--annotations <labels.tsv>] \
  [--reference <sc_reference.h5ad>] \
  [--cluster-key <col>] [--n-clusters 7] \
  [--seed 123] [--subsample <N>]
```

- `--input` 为 Visium `outs/` 时支持 `filtered_feature_bc_matrix.h5` 或 `filtered_feature_bc_matrix/`，并读取 `spatial/tissue_positions*.csv`（或 `.parquet`）与可选 `spatial/scalefactors_json.json`、组织图像；`.h5ad` 需 `obsm["spatial"]`（或 `obsm["spatial_coords"]`）。
- `--annotations` 为两列 TSV：`barcode`（或 `spot`）与 `label`，用于已知层标注/真值评估（非必需）；无标注也可运行。
- `--reference` 仅当提供单细胞参考时做去卷积；没有参考时在 `09.Deconvolution/README.md` 与报告中写“未提供单细胞参考，未做去卷积”，不得伪造结果。

### 输出（`<out>` 根目录即交付包）

必需文件：

- `delivery.json`、`figures/figures_manifest.json`、`summary.json`、`qc.json`、`run_manifest.json`
- `report.html`（与 `99.Report/report.html` 同内容），含「数据与分析流程」、探索性标注与内嵌图
- `99.Report/methods_zh.md`、`methods_en.md`、`figures.html`
- 编号目录（每个含 `README.md`）：
  `01.RawData/`、`02.QC/`、`03.Normalization/`、`04.Clustering_SpatialDomains/`、`05.SpatiallyVariableGenes/`、`06.Neighborhood_CoOccurrence/`、`07.Markers_Overlay/`、`08.LigandReceptor/`、`09.Deconvolution/`
- `98.SupFile/`：`crosscheck_pack/`（≥24 claim）、`engine_reference.json`、`software_versions.json`、`params.json`
- `00.ReadMe.html`、`MD5.txt`、`result_tree.html`

核心表：

- `04.Clustering_SpatialDomains/spatial_domains.tsv`：`spot,barcode,cluster,spatial_cluster,umap_1,umap_2,x,y`
- `05.SpatiallyVariableGenes/svg_moran.tsv`：`gene,moran_i,pvalue,padj`（按 padj 排序）
- `06.Neighborhood_CoOccurrence/nhood_enrichment.tsv`：`source,target,zscore,count`；`co_occurrence.tsv`（如可算）
- `07.Markers_Overlay/markers.tsv`：`cluster,gene,score,logfoldchange,pvalue,padj`
- `02.QC/spot_qc.tsv`：`spot,total_counts,n_genes,mt_frac,in_tissue`（有 tissue_positions 时）
- `qc.json`：含 `n_spots_raw`,`n_spots_filtered`,`n_genes`,`warnings` 等。

## 3. Web 工作台调用约定

- 后端只通过子进程调用上述 CLI 与既有 `omicsflow` 子命令，不重写分析逻辑；任务记录写 `<project>/runs.json` 与工作目录。
- 前端通过 `/api/...` 读取任务状态、进度、SSE 日志、交付目录树、figures_manifest、表格预览、report.html 与 zip 下载。
- 上传数据仅写入本机 `127.0.0.1` 服务的工作目录；页面固定标注“数据全程留在本机”。

## 4. 兼容性

- 新模态报告必须包含「数据与分析流程」章节（由运行记录自动生成，不手写），缺项留空不编造。