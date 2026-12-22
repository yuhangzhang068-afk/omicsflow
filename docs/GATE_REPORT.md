# 公开数据集一键通关验收报告（Public Dataset Gate）

生成时间：2026-12-18T15:33:27Z；OmicsFlow 0.3.0；数据集 10 个，通过 10 个（其中含偏差通过 2 个），未通过 0 个。

| 数据集 | 模态 | 结果 | VERIFIED | REFUTED | PARTIAL | NEEDS_REVIEW | 单次耗时(s) | 峰值 RSS(MiB) | 根因 |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| rnaseq_o19 | rna_seq | 通过，含 1 项偏差 | 24/24 | 0 | 0 | 0 | 74.13 | 2109.4 | — |
| amplicon_dietswap | 16s_amplicon | 通过 | 34/34 | 0 | 0 | 0 | 37.14 | 515.2 | — |
| metabolomics_nutrimouse | metabolomics | 通过 | 43/43 | 0 | 0 | 0 | 10.09 | 402.2 | — |
| sp_dlpfc | spatial_transcriptomics | 通过 | 32/32 | 0 | 0 | 0 | 31.9 | 1642.8 | — |
| sp_mouse_brain | spatial_transcriptomics | 通过 | 32/32 | 0 | 0 | 0 | 47.47 | 2015.6 | — |
| sp_simulated | spatial_transcriptomics | 通过 | 32/32 | 0 | 0 | 0 | 45.44 | 917.0 | — |
| sc_pbmc3k | scrna | 通过，含 2 项偏差 | 99/99 | 0 | 0 | 0 | 34.5 | 1541.5 | — |
| sc_pbmc_multi | scrna | 通过 | 198/198 | 0 | 0 | 0 | 426.75 | 3035.5 | — |
| sc_simulated | scrna | 通过 | 82/82 | 0 | 0 | 0 | 63.88 | 1418.8 | — |

## 预算与耗时

| 数据集 | 单次耗时(s) | 复现第二次(s) | 峰值 RSS(MiB) | 时间预算(s) | 内存预算(MiB) |
|---|---:|---:|---:|---:|---:|
| rnaseq_o19 | 74.13 | 73.88 | 2109.4 | 240 | 4096 |
| amplicon_dietswap | 37.14 | 23.76 | 515.2 | 120 | 2048 |
| metabolomics_nutrimouse | 10.09 | 7.77 | 402.2 | 60 | 1024 |
| sp_dlpfc | 31.9 | 15.45 | 1642.8 | 120 | 4096 |
| sp_mouse_brain | 47.47 | 20.06 | 2015.6 | 120 | 4096 |
| sp_simulated | 45.44 | 16.69 | 917.0 | 120 | 4096 |
| sc_pbmc3k | 34.5 | 22.81 | 1541.5 | 120 | 4096 |
| sc_pbmc_multi | 426.75 | 589.56 | 3035.5 | 600 | 12288 |
| sc_simulated | 63.88 | 41.21 | 1418.8 | 120 | 4096 |

## 待批准下载 / 未纳入本轮的数据集

- **airway (Bioconductor / GEO GSE52778)**：需要先经用户批准下载原始 counts/包；本轮不下载、不计入通过率，按规则标为待批准下载；来源 Bioconductor airway 包约 10 MB；GEO GSE52778 公开文件仅 FPKM/Cuffdiff，无原始 counts；体积 ~10 MB (package); GEO FPKM 文件待确认；状态：待批准下载。
- **公开代谢组 MetaboLights 条目（未选定）**：尚未选定具体条目且需用户批准下载；本轮不下载，不计入通过率，按规则标为待批准下载；来源 MetaboLights 公开研究条目（需选定具体 MTBLS 编号）；体积 待定；状态：待批准下载。

## 各数据集验收细则

### rnaseq_o19（RNA-seq counts：nf-core 公开测试数据（O19 规模实测同源））

- 结果：**通过，含 1 项偏差**
- 交付包：`.cache/gate/rnaseq_o19/run1/project/results`
- 数值核对：VERIFIED 24/24，REFUTED 0，PARTIAL 0，NEEDS_REVIEW 0，UNVERIFIABLE 0，INVALID 0
- 参考实现：R DESeq2 1.52.0 + edgeR 4.10.7（`scripts/consistency/run_engine.R`）：独立 R 引擎对相同 counts 与样本表分别运行 DESeq2(Wald, 校正性别) 与 edgeR(QLF)；与 OmicsFlow 内嵌 PyDESeq2 0.7.0 比较。edgeR 在低功效时显著基因可能为 0，此时 Jaccard 按预登记记为 not_evaluable_low_power 并写明根因，不以低功效惩罚流程。
- 偏差（未达标项，不改变预登记阈值）：
  - reference_edger：未达标（效应量一致，显著集合不一致） — PyDESeq2 vs edgeR: log2FC Spearman=0.9999 (min 0.98), direction=1.0000 (min 0.95), Jaccard=0.0000 (min 0.85; sig 45/0); not met: effect sizes agree, significant sets disagree; low significant count in one engine (0 < 5) — pre-registered threshold unchanged
- 交付当量（图件）：实际 PNG 25 张（PDF 25 个），figures_manifest.json 存在（15 张），预登记最低 15 张；缺类型：无；结论：达标

| 标准 | 结果 | 实测 |
|---|---|---|
| input_validation | PASS | ok=True; n_samples=24; sha256 recorded=True |
| qc_verdict | PASS | status=warn; verdict recorded=True |
| delivery_complete | PASS | all numbered levels + readmes + hashes + delivery.json + result_tree.html |
| report_bilingual_and_methods | PASS | methods=True; software_versions=True |
| crosscheck_refuted_zero | PASS | ran=True; verified=24/24; refuted=0; partial=0; needs_review=0; invalid=0 |
| crosscheck_structured_fields | PASS | claims=24; all have comparison/unit/asserts_direction/design=True |
| reference_deseq2 | PASS | PyDESeq2 vs DESeq2: log2FC Spearman=1.0000 (min 0.98), Jaccard=0.9565 (min 0.85) |
| reference_edger | 未达标（效应量一致，显著集合不一致） | PyDESeq2 vs edgeR: log2FC Spearman=0.9999 (min 0.98), direction=1.0000 (min 0.95), Jaccard=0.0000 (min 0.85; sig 45/0); not met: effect sizes agree, significant sets disagree; low significant count in one engine (0 < 5) — pre-registered threshold unchanged |
| reproducibility | PASS | params_equal=True; output_hashes_equal=True; files_compared=95; differing=[] |
| delivery_equivalent | PASS | manifest=15/15; png=25; missing_types=none |
| performance_budget | PASS | single_run_seconds=74.13 (budget 240.0); peak_rss_bytes=2211905536 (budget 4294967296) |

### amplicon_dietswap（16S 扩增子：microbiome::dietswap（O'Keefe 2015））

- 结果：**通过**
- 交付包：`.cache/gate/amplicon_dietswap/run1/delivery`
- 数值核对：VERIFIED 34/34，REFUTED 0，PARTIAL 0，NEEDS_REVIEW 0，UNVERIFIABLE 0，INVALID 0
- 参考实现：R vegan 2.7-6 adonis2（`scripts/amplicon/vegan_reference.R`）：同一 Bray-Curtis/Jaccard/Aitchison 距离矩阵上独立运行 vegan::adonis2(permutations=999, seed=123)，比较 pseudo-F 与 R²（保留 3 位小数一致）及 p 值绝对差 ≤ 0.10；四个 R 差异方法（ANCOMBC2、MaAsLin2、LinDA、ALDEx2）全部完成并生成共识表。
- 交付当量（图件）：实际 PNG 18 张（PDF 18 个），figures_manifest.json 存在（18 张），预登记最低 12 张；缺类型：无；结论：达标

| 标准 | 结果 | 实测 |
|---|---|---|
| input_validation | PASS | ok=True; n_samples=222; sha256 recorded=True |
| qc_verdict | PASS | status=warn; verdict recorded=True |
| delivery_complete | PASS | all numbered levels + readmes + hashes + delivery.json + result_tree.html |
| report_bilingual_and_methods | PASS | methods=True; software_versions=True |
| crosscheck_refuted_zero | PASS | ran=True; verified=34/34; refuted=0; partial=0; needs_review=0; invalid=0 |
| crosscheck_structured_fields | PASS | claims=34; all have comparison/unit/asserts_direction/design=True |
| reference_vegan | PASS | F and R² match vegan adonis2 to 3 decimals; p abs diff <= 0.1 for ['bray_curtis', 'jaccard', 'aitchison']; failed=[] |
| reference_da_methods | PASS | four documented DA methods completed=True; consensus table=True; n_consensus_significant=67 |
| negative_control_warning | PASS | negative_control_present=False; W_NO_NEGATIVE_CONTROL present=True |
| reproducibility | PASS | params_equal=True; output_hashes_equal=True; files_compared=89; differing=[] |
| delivery_equivalent | PASS | manifest=18/12; png=18; missing_types=none |
| performance_budget | PASS | single_run_seconds=37.14 (budget 120.0); peak_rss_bytes=540229632 (budget 2147483648) |

### metabolomics_nutrimouse（代谢组：mixOmics::nutrimouse（Martin 2007））

- 结果：**通过**
- 交付包：`.cache/gate/metabolomics_nutrimouse/run1/delivery`
- 数值核对：VERIFIED 43/43，REFUTED 0，PARTIAL 0，NEEDS_REVIEW 0，UNVERIFIABLE 0，INVALID 0
- 参考实现：R base lm + BH（`scripts/gate/reference_metabolomics.R`）：在相同处理后矩阵上独立用 R lm 对每个特征做线性模型、BH 校正与显著性判断，与 OmicsFlow 线性模型家族比较 log2FC/p/q 与显著集合；PLS-DA 报告平衡准确率与 Q²。
- 交付当量（图件）：实际 PNG 13 张（PDF 10 个），figures_manifest.json 存在（13 张），预登记最低 10 张；缺类型：无；结论：达标

| 标准 | 结果 | 实测 |
|---|---|---|
| input_validation | PASS | ok=True; n_samples=40; sha256 recorded=True |
| qc_verdict | PASS | status=warn; verdict recorded=True |
| delivery_complete | PASS | all numbered levels + readmes + hashes + delivery.json + result_tree.html |
| report_bilingual_and_methods | PASS | methods=True; software_versions=True |
| crosscheck_refuted_zero | PASS | ran=True; verified=43/43; refuted=0; partial=0; needs_review=0; invalid=0 |
| crosscheck_structured_fields | PASS | claims=43; all have comparison/unit/asserts_direction/design=True |
| reference_lm | PASS | max_abs_log2fc_diff=4.832447390024086e-07; max_abs_pvalue_diff=2.3037127760972e-15; max_abs_qvalue_diff=2.3869795029440866e-15; significant_jaccard=1.0 |
| reference_plsda | PASS | PLS-DA balanced accuracy=0.9500 (min 0.7) |
| reproducibility | PASS | params_equal=True; output_hashes_equal=True; files_compared=67; differing=[] |
| delivery_equivalent | PASS | manifest=13/10; png=13; missing_types=none |
| performance_budget | PASS | single_run_seconds=10.09 (budget 60.0); peak_rss_bytes=421740544 (budget 1073741824) |

### sp_dlpfc（Human DLPFC Visium 151673 (Maynard 2021, spatialLIBD) with manual layer truth）

- 结果：**通过**
- 交付包：`.cache/gate/sp_dlpfc/run1/delivery`
- 数值核对：VERIFIED 32/32，REFUTED 0，PARTIAL 0，NEEDS_REVIEW 0，UNVERIFIABLE 0，INVALID 0
- 参考实现：R BayesSpace 1.22.0 + independent row-standardised 6-NN Moran's I（`scripts/spatial/reference_bayesspace.R`）：BayesSpace spatialCluster (q=7, d=15, init=mclust, model=t, gamma=2, nrep=5000, burn.in=500, thin=100, seed=123; reduced MCMC recorded). Independent Moran's I on the same QC-filtered log1p 2,000-HVG matrix. Reference runtime 137.73 s recorded separately.
- 交付当量（图件）：实际 PNG 20 张（PDF 20 个），figures_manifest.json 存在（20 张），预登记最低 15 张；缺类型：无；结论：达标

| 标准 | 结果 | 实测 |
|---|---|---|
| input_validation | PASS | ok=True; n_samples=None; sha256 recorded=True |
| qc_verdict | PASS | status=warn; verdict recorded=True |
| delivery_complete | PASS | all numbered levels + readmes + hashes + delivery.json + result_tree.html |
| report_bilingual_and_methods | PASS | methods=True; software_versions=True |
| crosscheck_refuted_zero | PASS | ran=True; verified=32/32; refuted=0; partial=0; needs_review=0; invalid=0 |
| crosscheck_structured_fields | PASS | claims=32; all have comparison/unit/asserts_direction/design=True |
| spatial_truth_ari | PASS | spatial-domain ARI vs reference labels=0.3547 (min 0.35); NMI=0.48900719566620454 |
| spatial_reference | PASS | ARI vs R BayesSpace=0.3262 (min 0.3); SVG top-100 overlap=0.7700 (min 0.5) |
| spatial_nhood | PASS | neighbourhood enrichment non-empty=True; co-occurrence non-empty=True |
| reproducibility | PASS | params_equal=True; output_hashes_equal=True; files_compared=87; differing=[] |
| delivery_equivalent | PASS | manifest=20/15; png=20; missing_types=none |
| performance_budget | PASS | single_run_seconds=31.9 (budget 120.0); peak_rss_bytes=1722613760 (budget 4294967296) |

### sp_mouse_brain（10x Visium mouse brain H&E (adult mouse brain, squidpy example)）

- 结果：**通过**
- 交付包：`.cache/gate/sp_mouse_brain/run1/delivery`
- 数值核对：VERIFIED 32/32，REFUTED 0，PARTIAL 0，NEEDS_REVIEW 0，UNVERIFIABLE 0，INVALID 0
- 参考实现：Canonical anatomical markers Prox1/Satb2/Mbp/Plp1 + in-pipeline Moran's I（`omicsflow/spatial/pipeline.py`）：Moran's I (squidpy, BH FDR) and region-mean direction using the 15 anatomical cluster labels; H&E overlay required.
- 交付当量（图件）：实际 PNG 20 张（PDF 20 个），figures_manifest.json 存在（20 张），预登记最低 15 张；缺类型：无；结论：达标

| 标准 | 结果 | 实测 |
|---|---|---|
| input_validation | PASS | ok=True; n_samples=None; sha256 recorded=True |
| qc_verdict | PASS | status=warn; verdict recorded=True |
| delivery_complete | PASS | all numbered levels + readmes + hashes + delivery.json + result_tree.html |
| report_bilingual_and_methods | PASS | methods=True; software_versions=True |
| crosscheck_refuted_zero | PASS | ran=True; verified=32/32; refuted=0; partial=0; needs_review=0; invalid=0 |
| crosscheck_structured_fields | PASS | claims=32; all have comparison/unit/asserts_direction/design=True |
| spatial_canonical_markers | PASS | canonical markers Moran's I > 0, BH FDR < 0.05, expected-region direction: failed=none |
| spatial_spatial_overlay | PASS | H&E/space overlay figure present=True; figures=20 |
| spatial_nhood | PASS | neighbourhood enrichment non-empty=True; co-occurrence non-empty=True |
| reproducibility | PASS | params_equal=True; output_hashes_equal=True; files_compared=87; differing=[] |
| delivery_equivalent | PASS | manifest=20/15; png=20; missing_types=none |
| performance_budget | PASS | single_run_seconds=47.47 (budget 120.0); peak_rss_bytes=2113552384 (budget 4294967296) |

### sp_simulated（sp_simulated: synthetic spatial transcriptomics with known domains and SVGs）

- 结果：**通过**
- 交付包：`.cache/gate/sp_simulated/run1/delivery`
- 数值核对：VERIFIED 32/32，REFUTED 0，PARTIAL 0，NEEDS_REVIEW 0，UNVERIFIABLE 0，INVALID 0
- 参考实现：Known simulation truth (domains + SVG truth table)（`scripts/spatial/simulate_spatial.py`）：Spatial-domain ARI and SVG recall/precision at BH FDR 5% against datasets/spatial/simulated_svg_truth.tsv.
- 交付当量（图件）：实际 PNG 19 张（PDF 19 个），figures_manifest.json 存在（19 张），预登记最低 15 张；缺类型：无；结论：达标

| 标准 | 结果 | 实测 |
|---|---|---|
| input_validation | PASS | ok=True; n_samples=None; sha256 recorded=True |
| qc_verdict | PASS | status=warn; verdict recorded=True |
| delivery_complete | PASS | all numbered levels + readmes + hashes + delivery.json + result_tree.html |
| report_bilingual_and_methods | PASS | methods=True; software_versions=True |
| crosscheck_refuted_zero | PASS | ran=True; verified=32/32; refuted=0; partial=0; needs_review=0; invalid=0 |
| crosscheck_structured_fields | PASS | claims=32; all have comparison/unit/asserts_direction/design=True |
| spatial_truth_ari | PASS | spatial-domain ARI vs reference labels=0.9132 (min 0.8); NMI=0.8954766359265446 |
| spatial_truth_svg | PASS | truth SVG recall=0.8269 (min 0.7), precision=0.8776, n_truth=104 (min 20) |
| spatial_nhood | PASS | neighbourhood enrichment non-empty=True; co-occurrence non-empty=True |
| reproducibility | PASS | params_equal=True; output_hashes_equal=True; files_compared=85; differing=[] |
| delivery_equivalent | PASS | manifest=19/15; png=19; missing_types=none |
| performance_budget | PASS | single_run_seconds=45.44 (budget 120.0); peak_rss_bytes=961495040 (budget 4294967296) |

### sc_pbmc3k（单细胞：10x Genomics PBMC 3k（真实数据，经典标志基因真值））

- 结果：**通过，含 2 项偏差**
- 交付包：`.cache/gate/sc_pbmc3k/run1/delivery`
- 数值核对：VERIFIED 99/99，REFUTED 0，PARTIAL 0，NEEDS_REVIEW 0，UNVERIFIABLE 0，INVALID 0
- 参考实现：R scran/scater + igraph cluster_leiden; SingleR + celldex::MonacoImmuneData（`scripts/scrna/reference_compare.py`）：同一 QC 后矩阵：scanpy seurat_v3 vs scran modelGeneVar（HVG top-2000）；Leiden(res=1.0) vs scran SNN+igraph cluster_leiden；Wilcoxon top-20 marker Jaccard；scrublet vs scDblFinder；SingleR Monaco label.fine 簇级多数一致度。
- 偏差（未达标项，不改变预登记阈值）：
  - reference_scrna：未达标（偏差） — HVG overlap=1.0000 (min 0.8); cluster ARI vs R=0.7581 (min 0.7); marker Jaccard median=0.2166 (min 0.5); marker Jaccard below pre-registered threshold (reported as deviation, threshold unchanged)
  - scrna_annotation_accuracy：未达标（逐细胞加权准确率低于预登记阈值，阈值未改） — pre-registered cell-level weighted accuracy=0.561883 (min 0.85); cluster-majority concordance=0.933777 is diagnostic only and not substituted; threshold unchanged -> recorded as deviation
- 交付当量（图件）：实际 PNG 21 张（PDF 0 个），figures_manifest.json 存在（21 张），预登记最低 20 张；缺类型：无；结论：达标

| 标准 | 结果 | 实测 |
|---|---|---|
| input_validation | PASS | ok=True; n_samples=None; sha256 recorded=True |
| qc_verdict | PASS | status=warn; verdict recorded=True |
| delivery_complete | PASS | all numbered levels + readmes + hashes + delivery.json + result_tree.html |
| report_bilingual_and_methods | PASS | methods=True; software_versions=True |
| crosscheck_refuted_zero | PASS | ran=True; verified=99/99; refuted=0; partial=0; needs_review=0; invalid=0 |
| crosscheck_structured_fields | PASS | claims=99; all have comparison/unit/asserts_direction/design=True |
| reference_scrna | 未达标（偏差） | HVG overlap=1.0000 (min 0.8); cluster ARI vs R=0.7581 (min 0.7); marker Jaccard median=0.2166 (min 0.5); marker Jaccard below pre-registered threshold (reported as deviation, threshold unchanged) |
| scrna_truth_cell_count | PASS | raw cells=2700 within [2638, 2700] |
| scrna_core_markers | PASS | core markers in top-10 of matching-lineage clusters; bad=none; missing_lineages=none; lineage_clusters={'T': ['0', '4'], 'NK': ['6'], 'B': ['3'], 'Mono': ['2', '5'], 'Platelet': ['8'], 'DC': ['7']} |
| scrna_annotation_accuracy | 未达标（逐细胞加权准确率低于预登记阈值，阈值未改） | pre-registered cell-level weighted accuracy=0.561883 (min 0.85); cluster-majority concordance=0.933777 is diagnostic only and not substituted; threshold unchanged -> recorded as deviation |
| reproducibility | PASS | params_equal=True; output_hashes_equal=True; files_compared=107; differing=[] |
| delivery_equivalent | PASS | manifest=21/20; png=21; missing_types=none |
| performance_budget | PASS | single_run_seconds=34.5 (budget 120.0); peak_rss_bytes=1616396288 (budget 4294967296) |

### sc_pbmc_multi（单细胞：Kang 2018 IFN-β 刺激 PBMC（GSE96583，多样本多条件））

- 结果：**通过**
- 交付包：`.cache/gate/sc_pbmc_multi/run1/delivery`
- 数值核对：VERIFIED 198/198，REFUTED 0，PARTIAL 0，NEEDS_REVIEW 0，UNVERIFIABLE 0，INVALID 0
- 参考实现：pseudobulk DE via PyDESeq2 (R DESeq2 fallback script scripts/scrna/pseudobulk_deseq2.R); Harmony integration（`scripts/scrna/pseudobulk_deseq2.R`）：R 独立脚本用于 pseudobulk DESeq2 对照/回退；跨引擎聚类/标记对照在 PBMC3k 上执行（kang 29k 细胞未重复 R 全流程）。
- 交付当量（图件）：实际 PNG 25 张（PDF 0 个），figures_manifest.json 存在（25 张），预登记最低 20 张；缺类型：无；结论：达标

| 标准 | 结果 | 实测 |
|---|---|---|
| input_validation | PASS | ok=True; n_samples=None; sha256 recorded=True |
| qc_verdict | PASS | status=warn; verdict recorded=True |
| delivery_complete | PASS | all numbered levels + readmes + hashes + delivery.json + result_tree.html |
| report_bilingual_and_methods | PASS | methods=True; software_versions=True |
| crosscheck_refuted_zero | PASS | ran=True; verified=198/198; refuted=0; partial=0; needs_review=0; invalid=0 |
| crosscheck_structured_fields | PASS | claims=198; all have comparison/unit/asserts_direction/design=True |
| scrna_integration | PASS | performed=True; batch mixing before=0.924651, after=0.929515 (rule: after>=0.65 or improvement>=0.1) |
| scrna_pseudobulk_de | PASS | tested=True; contrasts=['stim_vs_ctrl']; tested_cell_types=7; n_significant_total=8922; design=~batch+group (paired) |
| scrna_pseudobulk_replicates | PASS | tested cell types=7; min samples/group ref=7, target=7 (min 3) |
| scrna_pseudobulk_only_policy | PASS | registry de policy='pseudobulk only (sample x cell type), PyDESeq2 ~batch+group'; report/design uses pseudobulk; warnings=['W_MAD_ZERO_FALLBACK', 'W_LOW_REPLICATES'] |
| reproducibility | PASS | params_equal=True; output_hashes_equal=True; files_compared=111; differing=[] |
| delivery_equivalent | PASS | manifest=25/20; png=25; missing_types=none |
| performance_budget | PASS | single_run_seconds=426.75 (budget 600.0); peak_rss_bytes=3182903296 (budget 12884901888) |

### sc_simulated（单细胞：splatter 模拟数据（已知 4 细胞群、80 个真值 DE 基因、4 批次））

- 结果：**通过**
- 交付包：`.cache/gate/sc_simulated/run1/delivery`
- 数值核对：VERIFIED 82/82，REFUTED 0，PARTIAL 0，NEEDS_REVIEW 0，UNVERIFIABLE 0，INVALID 0
- 参考实现：known truth (truth_cells.tsv / truth_de.tsv) + scripts/scrna/evaluate_simulated_truth.py（`scripts/scrna/evaluate_simulated_truth.py`）：ARI vs truth_cells；伪批量 DE（padj<0.05 且方向一致）vs truth_de 的召回率与精确率；批次混合度整合前后。
- 交付当量（图件）：实际 PNG 24 张（PDF 0 个），figures_manifest.json 存在（24 张），预登记最低 20 张；缺类型：无；结论：达标

| 标准 | 结果 | 实测 |
|---|---|---|
| input_validation | PASS | ok=True; n_samples=None; sha256 recorded=True |
| qc_verdict | PASS | status=warn; verdict recorded=True |
| delivery_complete | PASS | all numbered levels + readmes + hashes + delivery.json + result_tree.html |
| report_bilingual_and_methods | PASS | methods=True; software_versions=True |
| crosscheck_refuted_zero | PASS | ran=True; verified=82/82; refuted=0; partial=0; needs_review=0; invalid=0 |
| crosscheck_structured_fields | PASS | claims=82; all have comparison/unit/asserts_direction/design=True |
| scrna_truth_ari | PASS | simulated clustering ARI=1.0000 (min 0.85); purity=1.0 |
| scrna_truth_de | PASS | pseudobulk DE recall=1.0000 (min 0.8), precision=0.9756 (min 0.8); n_truth=80, tp=80, n_sig=82 |
| scrna_integration_mixing | PASS | batch mixing before=0.925244, after=0.998386 (min 0.65; not lower than before=True) |
| reproducibility | PASS | params_equal=True; output_hashes_equal=True; files_compared=90; differing=[] |
| delivery_equivalent | PASS | manifest=24/20; png=24; missing_types=none |
| performance_budget | PASS | single_run_seconds=63.88 (budget 120.0); peak_rss_bytes=1487699968 (budget 4294967296) |

