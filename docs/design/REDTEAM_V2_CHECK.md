# V2 交付物独立红队 / 质量审计报告

- 审计日期：2026-12-19（Asia/Shanghai）
- 审计角色：独立红队/质量审计子 Agent（只读审计，未修改任何交付物或源码）
- 审计范围：
  - `.cache/gate_test_rna3/rnaseq_o19/run1/project/results`（RNA-seq 交付）
  - `.cache/gate_test_amp/amplicon_dietswap/run1/delivery`（16S 交付）
  - `.cache/gate_test_metab/metabolomics_nutrimouse/run1/delivery`（代谢组交付）
  - `.cache/public_airway/delivery_v2`（公开 GSE52778 一键交付）
  - 辅助核对：`.cache/gate_test_rna2/rnaseq_o19/run{1,2}`、`.cache/scrna_deep_probe/pkg`、`.cache/multiomics_deep_probe/pkg`、`.cache/spatial_deep_probe/pkg`
  - 仓库源码：`omicsflow/`、`scripts/`（抽查）
- 依据：仅依据磁盘实际文件内容、哈希、图像像素统计、manifest 与源码；不采信文档自述。

---

## 0. 结论摘要

| 项目 | 结果 |
|---|---|
| 是否存在凑数/伪造数据 | **未发现**（无复制模板充数、无全 0/全 NaN 占位表冒充结果、无空白噪声图冒充数据图、无硬编码结果数字） |
| 20 文件独立随机抽查 | **20 / 20 PASS**（含 2 项说明性注解：`reference_consistency` 副本 md5 相同；UMAP 图稀疏但为真实 12 样本） |
| 全包扫描 | 4 个主包共 2,914 文件；空白/近空白图仅 2 张（同一张显式「多分类变量不做 ROC」占位图在 airway 以 2 个文件名出现）；PDF 全部 `%PDF-` + `%%EOF` 有效；header-only 表 11 个（均有 rows=0 / 显式原因，属诚实空结果） |
| P0 阻断项 | **0** |
| P1 问题 | **4**（airway 文档夸大 deep 富集交付；spatial 模块存在运行期联网；airway 交付包泄露本地用户绝对路径；parity 账本多组学状态被实际交付否定） |
| P2 问题 | **9**（账本计数列陈旧/缺失、ROC 占位图重复计数、ReadMe 与目录树重复、跨目录副本重复、3 张 PNG 缺 PDF、gate n_samples 表述、固定时间戳、web 内置示例硬编码本地缓存路径、WGCNA 低信息量/rna3 无 run2 留存等） |
| 是否需要阻断 V2 交付 | **不需要因“伪造/凑数”阻断**；但 P1 项（尤其文档夸大、multi-omics 账本、路径泄露、spatial 联网）应在对外交付/宣称前修复 |

---

## 1. 方法与环境

- 环境：macOS arm64，Python 3.12（系统 `python3`），Pillow 13.0.0、numpy 2.3.5、pandas 2.3.3。
- 方法：
  1. 全量遍历 4 个主交付包，统计文件类型/大小/md5；按扩展名（PNG/PDF/TSV/CSV/全部）做重复 md5 分组。
  2. 图像完整性：Pillow 打开全部 PNG（`Image.load()` 验证），缩放到 ≤384px 灰度后计算像素标准差、直方图熵、主灰度占比（`dom_frac`）；空白判定 `std<2.0 或 dom_frac>0.995 或 entropy<0.05`；PDF 校验文件头 `%PDF-` 与尾部 `%%EOF`。
  3. 表格完整性：CSV 解析全部 `.tsv/.csv`，统计行/列、空表、单行表、全空列、常量列、重复行、占位字符串；对 deep manifest 逐项核对路径存在性与声明 rows/columns。
  4. Manifest 一致性：校验 `n_figures/n_tables` 与列表长度、每个 png/pdf/table 路径磁盘存在性、声明行列数与实际解析值。
  5. 文本泄露与静态扫描：正则扫描 `/Users/`、`/home/`、用户名；静态 grep 源码 `urllib|requests|http|socket|urlopen`；grep 数据集/样本名硬编码；检查受限许可资产（LM22/CIBERSORT、KEGG）与 git 跟踪资产。
  6. 可复现性：对 `.cache/gate_test_rna2/rnaseq_o19/run1` 与 `run2` 逐文件 md5 对比、对 `deep_manifest.json` 做结构化 JSON diff；比对 `oneclick.json` 与 `docs/PUBLIC_DATASET_SELFTEST.md`；抽查 `docs/parity/*.csv` 的「有/部分」行与交付实际内容。
  7. 目视检查：使用多模态读取直接打开 9 张不同分析族 PNG（含 1 张占位图）。
- 命令示例：
  - `python3 /tmp/rt/inventory.py`（全包清点 + md5 重复）
  - `python3 /tmp/rt/manifest_check.py`（manifest 路径/行列一致性）
  - `python3 /tmp/rt/sample20.py`（固定 seed 随机抽样审计）
  - `python3 /tmp/rt/fullscan.py`（全包图像/PDF/表格完整性）
  - `python3 - <<'PY' ... md5 对比 rna2 run1 vs run2 ... PY`

---

## 2. 反凑数 20 文件独立随机抽查

### 2.1 抽样方法

- 样本总体：`.cache/gate_test_rna3/rnaseq_o19/run1/project/results` 全部 **1,007** 个文件（PNG 349、PDF 349、TSV/CSV 264、其他 45）。
- 固定随机种子：`random.seed(20261219)`。
- 为保证跨类型/层级，按类型分层随机抽样：**PNG 7、PDF 3、TABLE 7、OTHER(JSON/TXT/HTML/YAML/MD) 3 = 20**；各层内用 `random.Random(20261219).sample(sorted_list, k)`，确定性可复现。
- 随机抽中文件的层级覆盖：`4.Differential`、`5.Enrichment/deep`（Hallmark/Reactome/GO CC leading-edge & curves）、`9.Advanced`（pathway_activity/integration/immune/tf_activity）、`1.QC`、`6.Report`、`0.SupFile/inputs`。

### 2.2 20 文件逐项结果

| # | 类型 | 路径（相对 results/） | 大小(B) | md5 前 10 | 实测要点 | 判定 |
|---:|---|---|---:|---|---|---|
| 1 | PNG | `9.Advanced/pathway_activity/figures/boxplots/treatment_Control_Treated_11_GOMF_LIPOTEICHOIC_ACID_BINDING.png` | 89,985 | b2aa7f7960 | 1470×1170 RGBA 300dpi，gray_std=36.83，唯一色 382，配对 PDF 有效（15,529B） | PASS |
| 2 | PNG | `5.Enrichment/deep/reactome/treatment_Control_Treated/curves/06_REACTOME_TGF_BETA_RECEPTOR_SIGNALING_IN_EMT_EPITHELIAL_TO_MESENCHYMAL_TRANSITION.png` | 207,973 | f766f30d62 | 2280×1500 300dpi，std=36.63，熵 1.318，配对 PDF 769KB 有效 | PASS |
| 3 | PNG | `9.Advanced/pathway_activity/figures/boxplots/treatment_Control_Treated_14_GOMF_PROTEIN_TYROSINE_THREONINE_PHOSPHATASE_ACTIVI.png` | 94,579 | bc0a9fdbe6 | 1470×1170 300dpi，std=41.70，配对 PDF 有效 | PASS |
| 4 | PNG | `9.Advanced/integration/figures/cross_view_correlation_heatmap.png` | 219,513 | 91e39d3ccb | 2256×2064 300dpi，std=59.26，熵 3.067，配对 PDF 有效 | PASS |
| 5 | PNG | `9.Advanced/immune/figures/F08_checkpoint_correlation_heatmap.png` | 349,336 | 93544dea5a | 2748×1992 300dpi，std=39.40，熵 4.423，唯一色 1974，配对 PDF 有效 | PASS |
| 6 | PNG | `5.Enrichment/deep/hallmark/treatment_Control_Treated/curves/11_HALLMARK_P53_PATHWAY.png` | 182,931 | 3124399e67 | 2280×1500 300dpi，std=38.63，配对 PDF 795KB 有效 | PASS |
| 7 | PNG | `9.Advanced/integration/figures/view_loadings_heatmap.png` | 155,767 | bdad6c12d4 | 1920×2028 300dpi，std=41.13，配对 PDF 有效 | PASS |
| 8 | PDF | `4.Differential/deep/figures/treatment_Control_Treated_heatmap_top_up.pdf` | 26,138 | 48f7cc46bd | `%PDF-1.4`+`%%EOF`；同 stem PNG 117KB，2034×1242 300dpi std=39.74 | PASS |
| 9 | PDF | `9.Advanced/pathway_activity/figures/pathway_activity_umap.pdf` | 15,126 | 80f4319f56 | PDF 有效；同 stem PNG 1680×1380，std=22.99/dom=0.979（稀疏但目视为 12 样本真实散点，非空图） | PASS（注） |
| 10 | PDF | `4.Differential/deep/figures/treatment_Control_Treated_ma_deep.pdf` | 212,573 | 0feab6e97c | PDF 有效；配对 PNG 2400×1620 std=28.04 | PASS |
| 11 | TSV | `5.Enrichment/deep/reactome/treatment_Control_Treated/leading_edge/REACTOME_GLUCONEOGENESIS.tsv` | 1,288 | 90b413805c | 35 行×5 列，表头 `gene,stat,rank,in_set,leading_edge`，无空/无重复，真实统计值；manifest 声明 35×5 一致 | PASS |
| 12 | TSV | `9.Advanced/immune/tables/T10_estimated_composition.tsv` | 3,241 | 6835c6e39c | 12 行×14 列，数值列为真实占比且每行和为 1.0（min 0.999999999999999），manifest 12×14 一致 | PASS |
| 13 | TSV | `9.Advanced/pathway_activity/tables/pathway_size_variance.tsv` | 15,838 | be9dad26fa | 150 行×7 列，150 个唯一通路，numeric 5 列，无重复/空列；manifest 150×7 一致 | PASS |
| 14 | TSV | `5.Enrichment/deep/go_cc/treatment_Control_Treated/leading_edge/GOCC_SNO_S_RNA_CONTAINING_RIBONUCLEOPROTEIN_COMPLEX.tsv` | 864 | f21601cbc5 | 24 行×5 列，真实 rank/stat，无占位；manifest 24×5 一致 | PASS |
| 15 | TSV | `9.Advanced/pathway_activity/tables/pathway_annotation.tsv` | 61,586 | 676dda937f | 150 行×5 列，含 mapped_genes 列表，真实注释；manifest 150×5 一致 | PASS |
| 16 | TSV | `9.Advanced/tf_activity/tables/tf_group_means.tsv` | 106,995 | b6655ad5d8 | 666 行×12 列，666 个唯一 TF，常量列均为设计列（contrast/variable/reference/target/n），真实均值/SD；manifest 666×12 一致 | PASS |
| 17 | TSV | `4.Differential/differential/treatment_Control_Treated.tsv` | 4,679,461 | fc86987e2e | 52,636 行×8 列（=n_genes），表头标准列，最后一行 padj 空属被过滤基因正常；md5 与 `0.SupFile/reference_consistency/pydeseq2/differential/...` 相同（复算副本，属预期别名） | PASS（注） |
| 18 | JSON | `1.QC/qc.json` | 6,306 | 1e209ed328 | JSON 合法，`n_samples=12,n_genes=52636,group_column=treatment,status=warn`，issues 记录检出比例警告，与交付一致 | PASS |
| 19 | HTML | `6.Report/report.html` | 29,607,410 | 62bfddecb2 | 完整 HTML（931 行，内嵌 base64 图片致体积大），title=`rnaseq_o19 · OmicsFlow 分析报告` | PASS |
| 20 | YAML | `0.SupFile/inputs/design.yaml` | 315 | ce99ff0bb8 | 合法 YAML，project=rnaseq_o19，group_column=treatment，levels=Control/Treated，1 个对比 | PASS |

- **20/20 PASS；0 FAIL**。
- 说明性注解（不计 FAIL）：
  - #9 `pathway_activity_umap.png` 灰度熵较低（0.241）仅因只有 12 个样本点（标题明确 `n=12 samples, 150 pathways`），非空白图；目视见第 5 节。
  - #17 与 `reference_consistency/pydeseq2` 副本 md5 相同，属「主结果 + 参考引擎复算副本」结构，未发现不同分析族的图/表互相复制。
- 抽样未抽中 WGCNA/16S/代谢组文件（随机结果），已在目视抽查与全包扫描补齐。

---

## 3. 全包扫描结果

### 3.1 规模、类型与唯一性

| 交付包 | 文件数 | 总字节 | PNG / PDF / 表 | 唯一 md5 | 重复 md5 组(ALL) | 空白图 | 无效 PNG/PDF | header-only 表 | <300B 文件 |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| rna3_run1 | 1,007 | 300,664,356 | 349 / 349 / 264 | 976 | 20 | 0 | 0 / 0 | 8 | 28 |
| amplicon | 437 | 52,687,393 | 113 / 113 / 166 | 428 | 9 | 0 | 0 / 0 | 0 | 29 |
| metabolomics | 336 | 20,711,593 | 104 / 101 / 89 | 329 | 6 | 0 | 0 / 0 | 0 | 26 |
| airway_v2 | 1,134 | 251,301,060 | 390 / 390 / 314 | 1,119 | 15 | 2（同一图两文件名） | 0 / 0 | 3 | 14 |

注：细胞类型明细：RNA 349 PNG 全部有同 stem PDF；16S 113/113 成对；代谢组 104 PNG / 101 PDF（仅 3 个顶层 PNG 无 PDF，见 P2）；airway 390/390 成对。

### 3.2 图像/PDF 有效性

- 全部 956 张主包 PNG 均可被 Pillow 正常解码，无损坏/截断文件；全部 953 个 PDF 均以 `%PDF-` 开头且含 `%%EOF`。
- 像素统计（缩略至 ≤384px 灰度）：最小 `gray_std` 分别为 RNA 14.05、16S 14.96、代谢组 13.65、airway 4.44；仅 airway 2 张被判为近空白（`std=4.44, dom=0.9952, entropy=0.076`）。
- 目视确认这 2 张为同一文件（md5 完全相同）的占位图，画面居中文字「多分类变量不做 ROC」，并非噪声/空白损坏（见 3.3 与第 5 节）。
- 最小文件：RNA PNG 43,204B / PDF 4,757B；16S PNG 68,890B / PDF 5,480B；代谢组 PNG 50,696B / PDF 4,815B；airway PNG 23,280B（占位图）/ PDF 5,478B。无零字节文件。

### 3.3 重复内容与「不同 stem 同 md5」检测

- **PNG/PDF 重复（按 md5）**：
  - RNA：5 组，均为同一分析结果在 `4.Differential/plots/`、`5.Enrichment/plots/`、`0.SupFile/reference_consistency/pydeseq2/plots/` 三处副本：`pca`、`sample_distance`、`treatment_Control_Treated_{volcano,ma,top_genes_heatmap}`（每组 PNG 与 PDF 各 3 份，共 15 个 PNG+15 个 PDF 文件）。
  - airway：6 组：上述 `4.Differential/plots/` ↔ `5.Enrichment/plots/` 5 个同名 stem（pca/sample_distance/volcano/ma/top_genes_heatmap）各 2 份；另 **不同 stem 同 md5**：`9.Advanced/clinical/figures/F_group_cell_line_roc_markers.png` 与 `F_group_cell_line_roc_cv.png` 完全相同（PDF 同样相同）——均为「多分类变量不做 ROC」占位图。
  - 16S / 代谢组：PNG、PDF 均无重复 md5（113/113、104/101 均唯一）。
- **表文件重复（按 md5）**：
  - RNA 8 组：`5.Enrichment/4.PPI/*edges_{all,up,down}` 3 个 header-only 表相同；`nodes_{all,up}` 相同；`pathway_{up,down}regulated` 两个 0 行表相同；`tf_{up,down}regulated` 两个 0 行表相同；`T_group_treatment/group_pathway_association.tsv` 相同；`4.Differential/{differential/...,normalised_counts,vst_counts}` 与 `0.SupFile/reference_consistency/pydeseq2/...` 副本相同（3 组）。
  - 16S 8 组：`env_assoc_group`==`env_associations_all`；`differential_consensus`==`da/consensus`；`da_input_table`==`feature_table_absolute`；`da_input_obs`==`vegan/observations`；`0.SupFile/inputs/observations`==`2.Mapping/observations`；`0.SupFile/inputs/table`==`3.Quant/feature_table`；`taxa_pca_samples_Genus`==`pca_hellinger_coords`；`taxa_pca_variance_Genus`==`pca_hellinger_variance`。均为同源数据别名/输入镜像，内容真实。
  - 代谢组 5 组：`gsea_results`==`pathway_enrichment`==`gsea_running_scores`（三表均为同一行 `NOT_APPLICABLE / 未提供 --pathways 文件`）；`differential_linear`==`figures/data/volcano_data`；`plsda_cv`==`deep/plsda_cv_folds`；`inputs/observations`==`2.Mapping/observations`；`annotation_class_summary`==`annotation_pathway_summary`（均 `NOT_APPLICABLE`）。
  - airway 2 组：`T_group_treatment_pathway_association`==`T_group_group_pathway_association`；`ora/reactome/..._ORA_up`==`..._ORA_down`（均 header-only）。
- **其他重复**：4 个主包均出现 `result_tree.html` md5 == `00.ReadMe.html`（完全相同目录树 HTML）。
- **结论**：重复均为**跨目录副本 / 同源别名 / 显式 NOT_APPLICABLE 空结果 / 同一个占位图换名**，未发现不同分析结果的图/表被复制粘贴充数；`F_group_cell_line_roc_cv/markers` 与显式空表属于「低信息/占位」应清理，但不构成伪造。

### 3.4 极小文件 / 空表 / 单行表

- 极小文件（<300B）：RNA 28、16S 29、代谢组 26、airway 14；逐项查看均为合法输入（observations/contrasts/design 小表）、显式 `NOT_APPLICABLE` 说明、header-only 空结果表、或 summary 单行表，无乱码/截断。
- header-only 表（仅表头，0 数据行）：
  - RNA 8 个：`5.Enrichment/4.PPI/treatment_Control_Treated_edges_{all,up,down}.tsv`、`nodes_down.tsv`、`9.Advanced/pathway_activity/tables/pathway_{up,down}regulated.tsv`、`9.Advanced/tf_activity/tables/tf_{up,down}regulated.tsv`。deep_manifest 均声明 `rows=0`，caption 明确写「边 n=0…节点数 n=1<2，无法构建互作边」「共 0 行」等。
  - airway 3 个：`5.Enrichment/tables/ora/reactome/treatment_Untreated_Dexamethasone_ORA_{up,down}.tsv`、`9.Advanced/pathway_activity/tables/pathway_downregulated.tsv`（与 deep 富集失败相关，见 P1）。
- 单行表：RNA 11、16S 7、代谢组 13、airway 10。抽查均为合法的 1 行汇总（如 16S `bray_curtis_vegan.tsv` adonis 结果、`network_summary.tsv` 网络统计；代谢组 `oplsda_metrics.tsv` 真实指标；airway `T_group_cell_line_test_summary.tsv` Kruskal 结果、`gene_selection_summary.tsv` 基因选择统计）。代谢组/airway 中许多单行表是显式 `NOT_APPLICABLE`（如 `injection_drift.tsv`、`qc_sample_evaluation.tsv`、`metabolite_annotation.tsv`、`annotation_status.tsv`），属诚实降级。
- 「placeholder」正则命中（RNA 3 文件、airway 4 文件）经逐行核对均为 `ectodomain` 包含子串 `todo` 的误报，无占位文本。

### 3.5 Manifest 与磁盘一致性

| Manifest | 声明图/表 | 列表长度 | 缺失路径 | 行列不符 | 备注 |
|---|---:|---:|---:|---:|---|
| RNA `0.SupFile/deep_manifest.json` | 324 / 249 | 324 / 249 | 0 | 0 | 9 个 family 全部列出；`figure_index.tsv` 325 行（含表头=324 数据）、`table_index.tsv` 250 行一致；磁盘实际 PNG 349（含 deep 图 + 顶图）与 manifest 关系已核对无缺失 |
| 16S `0.SupFile/amplicon_deep_manifest.json` | 95 / 143 | 95 / 143 | 0 | 0 | `summary.totals={files:345,figures:95,tables:143}`，与 8 个编号层级对应；`levels_summary` 中的样本/特征数与交付表一致（如 222 样本、110 features、Phylum 6/Family 19/Genus 110） |
| 代谢组 `0.SupFile/metabolomics_deep_manifest.json` | 91 / 75 | 91 / 75 | 0 | 0 | 无 `pdf` 缺省字段；`summary.counts={figures:91,tables:75,files:267}` |
| airway `0.SupFile/deep_manifest.json` | 302 / 247 | 302 / 247 | 0 | 0 | **仅 8 个 family**：qc_diff 92/44、wgcna 78/79、pathway_activity 30/16、tf_activity 28/17、immune 12/14、clinical 37/41、ml_biomarkers 12/17、integration 13/19；**enrichment 不在 manifest** |

- README / delivery.json 文件计数核对：`delivery.json` 各层级计数与 README `【文件清单】共 N 个文件` 均**不含该层 readme.txt 自身**，与磁盘一致（如 airway 5.Enrichment 声明 219，磁盘 220 含 readme；9.Advanced 声明 394，磁盘 395）。无虚报文件数。
- 表头行列数与 manifest 一致，抽查 8 个深度表全部匹配（见 2.2）。

### 3.6 路径泄露、硬编码、网络、受限资产

- **绝对用户路径泄露**：
  - RNA / 16S / 代谢组：0 命中。
  - airway：**1 个文件命中**：`0.SupFile/oneclick/run_manifest.json` 中 `"executable": "<repo>/.venv-sc/bin/python"`（及同段环境信息，共 2 次 `/Users/` 命中）。见 P1-3。
- **运行期联网（静态 grep `urllib|requests|http|socket`）**：
  - 白名单/显式命令：`omicsflow/geo.py`（`omicsflow geo fetch` / `deliver --geo`，NCBI FTP）、`omicsflow/genesets.py`（`genesets fetch` 下载 GO BP）、`omicsflow/datasets/fetch_*.py`、`scripts/fetch_advanced_data.py`、`scripts/fetch_extra_genesets.py`、`scripts/red_team_checks.py` 等，均属用户显式触发或脚本。
  - **非白名单运行路径**：`omicsflow/spatial/pipeline.py:203` `socket.create_connection(("omnipathdb.org", 443), timeout=2.0)`；调用点 `omicsflow/spatial/pipeline.py:485 lig_df, lig_status = _ligrec(adata, seed)`。仅由环境变量 `OMICSFLOW_GATE=1` 跳过（line 199-200），未受 `omicsflow/security.py` 离线拦截（该模块仅被 `cmd_offline_check` 引用，未在 pipeline 运行前安装）；非 gate 的普通 spatial 运行会真实联网探测，且后续 `squidpy.gr.ligrec` 依赖 OmniPath。见 P1-2。
  - `omicsflow/web/app.py` 的 `restart` JS 引用 `http` 仅为本地工作台服务；无外部调用。
- **硬编码数据集/样本名检查**：
  - 源码中出现的数据集名均为公开演示/帮助文本：`omicsflow/geo.py:245`、`cli.py:83-84,110`（GSE52778/GSE 示例）、`gate.py:1053,1263,1393,1593`（dietswap/nutrimouse 公开 gate 示例）、`scripts/scrna/prepare_kang2018.py`（GSE96583 数据准备脚本）、`scripts/gate/*`（gate 脚本）。
  - **未发现** 在分析算法中硬编码 `Sample1..Sample12`、`GSM1275862...`、结果数字（如 45 个显著基因、特定 log2FC/p 值）。
  - `omicsflow/web/app.py:262-263` 硬编码读取 `repo/.cache/gate_probe/dietswap_table.tsv` 与 `dietswap_obs.tsv` 作为 web 内置示例（`builtin: amplicon_dietswap`），属本地缓存路径依赖，干净检出会 400（见 P2-7）。
  - `omicsflow/t5figures.py:168,359-360` 使用 `np.random.default_rng(...).normal(...)`，核对确认仅为散点**横向 jitter 偏移**，y 值来自真实数据；`rnaseq_deep.py`/`metabolomics_deep.py`/`amplicon_deep.py` 中随机数用于置换检验/抖动/模拟夹具，未见「缺数据时用随机数造结果」路径（相反大量 `NOT_APPLICABLE`/`未伪造` 分支）。RNA `0.SupFile/t5_figures.json` 仅复制 `5.Enrichment/plots/figures_manifest.json` 的 15 个真实图元数据。
- **受限许可资产**：
  - `LM22` / `CIBERSORT`：仓库与 4 个主包中**未捆绑** LM22 矩阵；`finding` 的字符串命中均为免疫模块明确声明「未使用 CIBERSORT/LM22」的免责声明（`omicsflow/rnaseq_immune.py:4-5,1417,1469`；交付件 `9.Advanced/immune/...`、report、deep_manifest）。
  - `KEGG`：未捆绑 KEGG 大文件/GMT；`genesets.py:5-7` 声明不内置不自动下载；代谢组 `metabolomics_deep.py:5857` 输出 `DISABLED_LICENSING` 状态表（`5.Enrichment/deep/tables/kegg_network_status.tsv`）；交付包中未发现 KEGG 网络图/基因集文件。
  - git 跟踪的资产仅：`h.all.v2023.2.Hs.symbols.gmt`（48KB）、`c5.go.cc/mf`（Hs）748/928KB、`m5.go.cc/mf`（Mm）、demo GMT（`mh.all.v2022.1.Mm.symbols.gmt`）与 `immune_markers.json`，均为 MSigDB CC BY 4.0 / 公开文献事实性 marker 列表；`.cache/genesets` 下 reactome/wikipathways/go:bp 为本地缓存（未跟踪），无误捆绑受限 KEGG/LM22。

---

## 4. 可复现性与诚实性核对

### 4.1 RNA run1 / run2 哈希核对

- `.cache/gate_test_rna3/rnaseq_o19/` 仅有 `run1`（无 run2 目录）；`.cache/gate_test_rna2/rnaseq_o19/` 有 `run1` 与 `run2`，用于独立核对。
- **rna2 run1 vs run2**（均为 1,007 文件，逐文件 md5）：
  - 相同 **999 / 1007**；不同 **8** 个：
    - `0.SupFile/deep_manifest.json`（仅 `families.*.seconds` 9 个计时字段不同，如 qc_diff 21.685→20.363、enrichment 56.868→80.739；JSON 结构/图数/表数/所有数值摘要均相同）
    - `0.SupFile/readme.txt`、`6.Report/readme.txt`、`00.ReadMe.html`、`6.Report/report.html`、`6.Report/report_en.html`、`delivery.json`、`result_tree.html`（时间/字节/哈希刷新差异）
  - **全部 349 PNG、349 PDF、261 TSV 的 md5 完全一致**（数据与图件 100% 字节复现）。
- **rna3 run1** 的 `deep_manifest.json` 中所有 `seconds=0.0`（源码 `omicsflow/rnaseq_deep.py:332-370`：`seconds: 0.0 if reproducible else ...`），从而 gate 的 `worker_result.json` 记录 `reproducibility: params_equal=True, hashes_equal=True, files_compared=1007, diff_files=[]`。
- 对照历史：`gate_test_rna2/gate_report.md` 当时因 `deep_manifest.json/readmes/html` 哈希不同 + peak_rss 5,267,963,904B > 4GB 判 **未通过**；`gate_test_rna3/gate_report.md` 已通过（含 1 项 edgeR 偏差），reproducibility PASS。
- 独立审计结论：**数据层可复现**（图/表逐字节一致）；文字/时间戳元数据存在可解释差异；rna3 通过固定时间戳 + 将 `seconds` 置 0 + gate 规范化（排除 timing/MD5 等）实现哈希一致。**遗留注意**：rna3 未保留 run2 目录，外部无法对 rna3 的第二次运行做独立复算，只能依据 worker_result 与 rna2 对照（P2 记录）。

### 4.2 airway oneclick.json vs `docs/PUBLIC_DATASET_SELFTEST.md`

| 核对项 | 文档自述 | 实际文件 | 结论 |
|---|---|---|---|
| 耗时 | 160.6s（oneclick total=160.4, pipeline=158.45；real 161.74） | `0.SupFile/oneclick/oneclick.json`: total_seconds=160.4, pipeline_seconds=158.45；`delivery_v2.log`: "160.6 秒"、real 161.74 | **一致** |
| 文件数 | 1,134 | 磁盘 1,134 | **一致** |
| 图数/表数 | 390 张不同图 / 314 张不同表 | 390 PNG+390 PDF（390 stems）/ 314 表文件 | **一致** |
| deep 图/表 | 302 图 / 247 表 | `deep_manifest.json`: 302 / 247（8 个 family） | **数字一致，但 family 数不一致** |
| deep 分析族 | 文档 line 23：「深度分析 **9 个分析族**：302 张图 / 247 张表（含 GO CC/MF/BP + Reactome + **WikiPathways** + Hallmark、…）」 | `oneclick.json` `deep`: **8 个 ok + enrichment.status="error"（0 图/0 表）**；`deep_manifest.families` 仅 8 项；`5.Enrichment/deep/` 仅 go_bp/go_cc/go_mf/hallmark/reactome 5 目录，**无 wikipathways**；reactome 仅 2 个文件（`ora_bubble.png/pdf`），其 `ORA_up/down` 为 header-only；deep 富集 166 个文件未进入 deep_manifest | **夸大/不一致（P1-1）** |
| gene sets | 文档 line 9：「NPG 期刊色板与**全部 6 个离线基因集**」 | `oneclick.json.gene_sets` 列 6 项；但 `0.SupFile/oneclick/project.yaml` 与 `run_manifest.json` 中 `gene_sets: null`、`enrichment.gmt: null`、`gene_set: hallmark`；实际 deep 仅 5 个集合目录（wiki 0 文件） | **运行清单未记录、实际未交付全部 6 集（P1-1 附）** |
| QC/已知限制 | 记录 30,208 全零基因 warn、GSEA 排序重复 | `1.QC/qc.json` status=warn, `issues[0].code=Q_DETECTED_GENES_WARN`；报告含对应说明 | **一致**（但未在「已知限制」中披露 deep enrichment error） |

### 4.3 parity 账本抽查（≥8 个「有/部分」行）

抽查对象：`docs/parity/*.csv` 与对应实际交付（RNA→rna3_run1，16S→amp，代谢组→metab，scRNA→`.cache/scrna_deep_probe/pkg`，multi_omics→`.cache/multiomics_deep_probe/pkg`，spatial→`.cache/spatial_deep_probe/pkg`）。

| 账本行 | 行号 | our_status | 账本声明（files/figs/tabs） | 实际交付证据 | 判定 |
|---|---:|---|---|---|---|
| rnaseq / `0.SupFile / GOclassification` | rnaseq.csv:4 | 有 | 0 / 0 / 0 | 实际 `0.SupFile/GOclassification/` 有 7 文件（3 PNG + 3 PDF + `go_classification_counts.tsv` 720KB），deep_manifest 11 处引用 | 状态有证据；**计数列失真** |
| rnaseq / `5.Enrichment / 3.Reactome ORA` | rnaseq.csv:28 | 有 | 0 / 0 / 0 | `5.Enrichment/deep/reactome/` 38 文件 + `tables/ora/reactome/*_ORA_{up,down}.tsv` + GSEA 表 | 状态有证据；**计数列失真** |
| rnaseq / `5.Enrichment / 4.PPI` | rnaseq.csv:30 | 有 | 0 / 0 / 0 | `5.Enrichment/4.PPI/` 6 表全部存在，但 `nodes_all/up` 仅 1 行、`edges_all/up/down` 均 0 数据行（header-only），caption 称 n=1<2 无法构边 | **夸大**：仅 1 个节点无法构建 PPI 网络，宜标「部分」 |
| rnaseq / `8.WGCNA / 1–4` | rnaseq.csv:39-42 | 有 | 均为 0 / 0 / 0 | `8.WGCNA/` 共 57 文件（18 图、19 表，含 W1–W10、M1/M2 模块、hub edgelist） | 状态有证据；**计数列失真** |
| amplicon / `数据信息管理` | amplicon.csv:2 | 有 | 24 / 0 / 12 | `01.DataInfo/` 实际 17 文件（4 PNG、8 TSV） | 状态有证据；**计数不符** |
| amplicon / `03.TaxonVisual` | amplicon.csv:5 | 有 | 16 / 8 / 0 | 实际 92 文件（28 PNG、35 TSV） | 状态有证据；**计数严重低估** |
| amplicon / `04.AlphaDiversity` | amplicon.csv:8 | 有 | 9 / 4 / 1 | 实际 54 文件（15 PNG、23 TSV） | 状态有证据；**计数严重低估** |
| amplicon / `08.FunctionPrediction` | amplicon.csv:19-22 | 部分 | 0 / 0 / 0 | `08.FunctionPrediction/` 仅 `NOT_APPLICABLE.txt` + `readme.txt`，说明未提供 function_table；不伪造 | **符合（诚实降级）** |
| metabolomics / `评估 / ROC` | metabolomics.csv:16 | 有 | 0 / 0 / 0 | `9.Advanced/metabolomics/{figures,tables}/roc_*`：3 PNG + PDF + `roc_metrics.tsv`/`roc_oof_predictions.tsv`/`roc_curve_data.tsv` | 状态有证据；**计数列失真** |
| metabolomics / `QC / 样本 CV` | metabolomics.csv:2 | 有 | 4 / 1 / 1 | `1.QC/deep/` 共 28 文件、8 PNG（含 `cv_distribution`） | 状态有证据；**计数列失真** |
| scrna / `功能富集` | scrna.csv:10 | 有 | 11 / 0 / 10 | `10.Enrichment/` 65 文件，20 PNG + 20 PDF + 24 TSV（deep 14 表 + 顶层）；notes 称 20 图/14 表与 deep 一致 | 状态有证据；顶层计数列失真 |
| scrna / `细胞通讯` | scrna.csv:12 | 部分 | 1 / 0 / 0 | `12.CellCellCommunication/` 19 文件，6 PNG + 6 TSV | 状态有证据；**计数列失真** |
| multi_omics / `典型相关分析 CCA`、`WGCNA 多组学共表达`、`MOFA2`、`mixOmics DIABLO`、`共识聚类` | multi_omics.csv:5,9,10,11,12 | 均「有」 | 均 0 / 0 / 0，且 13 行 notes 完全复制粘贴 | 交付包 `multiomics_deep_probe/pkg/0.SupFile/multiomics_deep_manifest.json`: `mode="gene_level_concordance"`，`summary.limitations[0]` 明确「公开输入只有基因级两列效应量（无样本级矩阵），**无法执行样本级差异表达、样本级 CCA/DIABLO/MOFA2/共识聚类**」；pkg 实际图为 78 图/80 表（全部为基因级一致性/Hallmark 图）。notes 自称依据「样本级多组学模式（合成真值+R 参考验证）」，并非真实交付数据 | **无实际交付证据 / 夸大（P1-4）**；13 行 notes 模板化属 P2 |
| spatial / `差异基因富集 GO/KEGG/Reactome` | spatial.csv:8 | 有 | 0 / 0 / 0 | `07.Markers_Overlay/deep/tables/enrichment_{gsea_hallmark,ora_summary,ora_top,status,gsea_top}.tsv` 与 2 PNG 存在；notes 路径写「07/deep 与 04/deep」与实际 `07.Markers_Overlay/deep` 命名略不符 | 状态有证据；**计数列/路径表述陈旧** |
| spatial / `受配体分析` | spatial.csv:13 | 部分 | 1 / 0 / 0 | `08.LigandReceptor/deep/` 8 表 8 图，`lr_status.tsv` 为 `ok / curated ligand-receptor domain-pair product score`（未联网 curated 实现） | 状态证据更强于 notes 所述「not_run」；notes 陈旧 |

小结：
- 多数「有/部分」状态**有磁盘证据支持**，但**计数列大量陈旧为 0 或与当前交付严重不符**（rnaseq 至少 8 行、amplicon 3 行明显不符、metabolomics/scrna/spatial 多行 0 计数），账本与当前交付脱节。
- **实质夸大**：`multi_omics.csv` 5 行把仅「合成真值样本级验证」的 CCA/DIABLO/MOFA2/共识聚类标为「有」，而实际交付明确声明无法执行；`rnaseq.csv:30` PPI 在有 0 条边的情况下标「有」。

---

## 5. 代表性图目视抽查

直接打开 PNG（Read 多模态）观察 9 张，覆盖 8 个分析族 + 1 张占位图：

| # | 分析族 | 文件 | 目视观察 |
|---:|---|---|---|
| 1 | RNA 差异表达 | `4.Differential/plots/treatment_Control_Treated_volcano.png` | 真实火山图：横轴 log2 倍数变化、纵轴 -log10 校正 P；虚线阈值；灰点 10,174、蓝/橙空心点 27/17、实心 0/1；标注 Pklr/Klf4/Csrnp1/Narf/Arhgef18/Cdkn1a/Id1/Cx3cl1/Hes1/Zfp608；中文标签清晰、无乱码/截断 |
| 2 | RNA 差异热图 | `4.Differential/deep/figures/treatment_Control_Treated_heatmap_top_up.png` | 真实 18 个上调基因 × 12 样本 row z-score 热图，Sample1-6 蓝、Sample7-12 红，标签完整，无空白 |
| 3 | RNA GSEA | `5.Enrichment/deep/hallmark/treatment_Control_Treated/curves/11_HALLMARK_P53_PATHWAY.png` | 真实 GSEA 图：running enrichment score 曲线 + Hits 条码 + Rank metric；标题 `NES=-1.51, FDR=0.0207, p=0.00455`，框注 ES=-0.356/hits=194/29168/leading edge n=61；清晰无乱码 |
| 4 | RNA 通路活性 | `9.Advanced/pathway_activity/figures/pathway_activity_umap.png` | 真实但稀疏：`n=12 samples, 150 pathways`，12 个样本点按 Control(n=6)/Treated(n=6) 着色，坐标 UMAP1/UMAP2，无重叠/截断/乱码；点少是样本数所致 |
| 5 | RNA 免疫/临床相关性 | `9.Advanced/immune/figures/F08_checkpoint_correlation_heatmap.png` | 真实热图矩阵，格子/标签/色标完整，无乱码；结合像素熵 4.42 判为真实相关矩阵 |
| 6 | RNA WGCNA | `8.WGCNA/figures/W5_module_trait_heatmap.png` | 真实模块-性状热图（turquoise/blue × treatment_Treated/Control），格内 Pearson r 与 p 值（r=0.00/-0.00，p≈0.994/0.998）；真实但信息量低（仅 2 模块且相关≈0，见 P2 注） |
| 7 | RNA 多组学整合 | `9.Advanced/integration/figures/cross_view_correlation_heatmap.png` | 真实跨视图相关热图：[expr] Dus p6/Spry4/Dusp5/Fam84a/Fosl1/Areg 与 [path] HALLMARK_XENOBIOTIC/EPITHELIAL/… 的 12×12 矩阵，颜色刻度 -1~1 完整；长标签以 `…` 截断但可读 |
| 8 | 16S β 多样性 | `.cache/gate_test_amp/amplicon_dietswap/run1/delivery/05.BetaDiversity/figures/nmds_bray_curtis.png` | 真实 NMDS：222 样本点（AAM n=123 蓝 / AFR n=99 红），标题 `stress=0.121`，坐标与图例清晰，无空白/乱码 |
| 9 | 代谢组差异分析 | `.cache/gate_test_metab/metabolomics_nutrimouse/run1/delivery/4.Differential/figures/M5_volcano.png` | 真实火山图：19 个代谢物，11 个 `q < threshold` 橙色、8 个灰色；标注 C20.3n.6、C18.0、C16.1n.9、C18.2n.6 等真实脂质名，无乱码 |
| 10 | airway 临床占位图 | `.cache/public_airway/delivery_v2/9.Advanced/clinical/figures/F_group_cell_line_roc_cv.png`（与 `..._roc_markers.png` 同 md5） | 几乎全白，正中文字「多分类变量不做 ROC」；**显式 not-applicable 占位图**，非乱码/空白损坏；但同一内容以两个文件名各计 1 张图，属占位重复（P2-2） |

- 结论：目视 9/9 张真实数据图均为**真实数据绘制、中文可读、无截断/重叠/乱码/空图**；仅 1 张（两文件名）为显式占位图。

---

## 6. 问题清单

### P0（阻断交付 / 伪造证据）
- **无**。未发现：复制模板冒充结果、全 0/全 NaN 表充数、空白/噪声图冒充数据图、硬编码结果数字/样本名伪造、受限许可资产（LM22/KEGG）捆绑、manifest 指向不存在文件。

### P1（应在对外交付/宣称前修复）

1. **airway 自测文档夸大 deep 富集结果（9 个分析族 / 6 个基因集 / WikiPathways）**
   - 证据：`docs/PUBLIC_DATASET_SELFTEST.md:9`（「全部 6 个离线基因集」）、`:23`（「深度分析 9 个分析族：302 张图 / 247 张表（含 GO CC/MF/BP + Reactome + WikiPathways + Hallmark…）」）。
   - 实际：`.cache/public_airway/delivery_v2/0.SupFile/oneclick/oneclick.json` 中 `deep.enrichment = {status:"error", n_figures:0, n_tables:0}`；`0.SupFile/deep_manifest.json` 的 `families` 仅 8 项、无 enrichment；`5.Enrichment/deep/` 无 `wikipathways/`（0 文件），`reactome/` 仅 `ora_bubble.{png,pdf}` 2 文件，`5.Enrichment/tables/ora/reactome/*_ORA_{up,down}.tsv` 为 header-only；`project.yaml`/`run_manifest.json` 中 `gene_sets: null`、`gmt: null`。
   - 影响：文档将失败/未交付的 deep 富集列作已交付 9 族并点名 WikiPathways，属诚实性表述错误；报告 `6.Report/report.html` 与 oneclick.json 本身已如实显示 error，问题在自测文档。
   - 复核命令：`python3 -c "import json;d=json.load(open('.cache/public_airway/delivery_v2/0.SupFile/oneclick/oneclick.json'));print(d['deep']['enrichment'])"`；`find .cache/public_airway/delivery_v2/5.Enrichment/deep -maxdepth 1 -type d`。

2. **spatial 运行路径存在未守卫的联网调用**
   - 证据：`omicsflow/spatial/pipeline.py:203` `s = socket.create_connection(("omnipathdb.org", 443), timeout=2.0)`；调用点 `:485`；仅 `if os.environ.get("OMICSFLOW_GATE") == "1"`（`:199`）跳过；`omicsflow/security.py:44-49` 白名单未包含 `omicsflow/spatial/pipeline.py`，且 security 离线拦截未被 pipeline 运行前安装（全仓 grep 仅有 `cli.py:139 cmd_offline_check` 引用）。
   - 影响：普通（非 gate）spatial 运行默认会发起外网 TCP 连接，违反离线交付/运行期不联网承诺；`squidpy.gr.ligrec` 亦有 OmniPath 依赖。
   - 复核命令：`grep -rn "omnipathdb\|OMICSFLOW_GATE\|security" omicsflow/spatial/pipeline.py omicsflow/security.py`。

3. **交付包泄露本地用户绝对路径**
   - 证据：`.cache/public_airway/delivery_v2/0.SupFile/oneclick/run_manifest.json` 的 `environment.executable = "<repo>/.venv-sc/bin/python"`（2 次 `/Users/` 命中）；其余 3 个主包 0 命中。
   - 影响：交付给客户/外部时泄露本地用户名、仓库路径与虚拟环境路径；应在打包时替换为相对/基线名或脱敏。
   - 复核命令：`grep -rn "<home-prefix>/" .cache/public_airway/delivery_v2/0.SupFile/oneclick/run_manifest.json`。

4. **parity 账本多组学行被实际交付否定 / 状态夸大**
   - 证据：`docs/parity/multi_omics.csv:5,9,10,11,12`（CCA、WGCNA 多组学、MOFA2、DIABLO、共识聚类）标 `our_status=有`，但 `notes` 完全相同且称依据「样本级模式（合成真值+R 参考验证）」；实际交付 `.cache/multiomics_deep_probe/pkg/0.SupFile/multiomics_deep_manifest.json` `mode="gene_level_concordance"`，`summary.limitations[0]` 写明「公开输入只有基因级两列效应量（无样本级矩阵），无法执行样本级差异表达、样本级 CCA/DIABLO/MOFA2/共识聚类」；所有 13 行 `our_files/our_distinct_figures/our_distinct_tables` 均为 0/空。
   - 另：`docs/parity/rnaseq.csv:30`（PPI）标「有」但实际 6 表中 4 表 header-only、`nodes_all` 仅 1 行、0 条边，宜降为「部分」。
   - 影响：账本声称的能力与「实际交付证据」不一致，属把合成验证/未交付能力写成已交付。
   - 复核命令：`python3 -c "import json;d=json.load(open('.cache/multiomics_deep_probe/pkg/0.SupFile/multiomics_deep_manifest.json'));print(d['mode'],d['summary']['limitations'][0])"`；`sed -n '5p;9p;10p;11p;12p' docs/parity/multi_omics.csv`。

### P2（质量/一致性/卫生问题）

1. **parity 账本计数列大面积陈旧/为 0**：`docs/parity/rnaseq.csv:4,28,30,39-42`（实际有 7/38/6/57 文件却写 0）、`amplicon.csv:2,5,8`（实际 17/92/54 文件，账本 24/16/9）、`metabolomics.csv:2,16`、`scrna.csv:10,12`、`spatial.csv:8` 等多行 `our_files/figs/tabs` 与当前交付不符；`spatial.csv:13` notes 仍写「not_run」而实际 `08.LigandReceptor/deep/tables/lr_status.tsv` 为 `ok` 且已产出 6 图/6 表；`spatial.csv:8` 路径写「07/deep 与 04/deep」而实际为 `07.Markers_Overlay/deep`。应统一由脚本从实际交付回填计数并核对 notes。
2. **airway 近空白占位图 ×2（同 md5）被计入图数**：`9.Advanced/clinical/figures/F_group_cell_line_roc_cv.png` 与 `F_group_cell_line_roc_markers.png` 内容为「多分类变量不做 ROC」，两者 PNG/PDF md5 完全相同，仍计入 clinical 37 张 / deep 302 张；建议合并为 1 张 not-applicable 说明图或从图数中剔除并显式标注 `not_applicable`。
3. **跨目录副本重复**：RNA `4.Differential/plots` ↔ `5.Enrichment/plots` ↔ `0.SupFile/reference_consistency/pydeseq2/plots` 5 个图 stem 各有 PNG+PDF 三份（15+15 文件）；airway `4.Differential/plots` ↔ `5.Enrichment/plots` 5 stem 双份；4 包均存在 `00.ReadMe.html` 与 `result_tree.html` md5 完全相同。若非兼容旧路径需要，建议去重或说明。
4. **代谢组 3 张 PNG 无配对 PDF**：`4.Differential/figures/{volcano,pca,qc_cv}.png` 仅有 PNG，其他 101 图均 PNG+PDF 成对；`figures_manifest.json` 引用了这 3 个 PNG，功能上不缺失但交付形式不一致。
5. **gate `input_validation` 的 n_samples 与交付实际样本数不一致**：RNA `0.SupFile/gate_input_validation.json` 与 `gate_report.md` 写 `n_samples=24`（计数矩阵确有 24 个样本列），但 `0.SupFile/inputs/observations.tsv` 仅 12 样本、QC/差异分析/报告均为 12 样本；建议注明「输入矩阵 24 列 / 分析匹配 12 样本」以免误读。
6. **固定时间戳语义**：RNA/16S/代谢组 `delivery.json`、各 readme 写 `created/refreshed = 2026-12-16 00:00:00 +0800`（由 gate `FIXED_TIMESTAMP` 固定），而磁盘文件时间为 2026-12-19；属确定性交付设计，但对外可能被理解为真实生成时间，建议在 `readme`/`delivery.json` 增加 `timestamp_policy: fixed_for_reproducibility` 说明。
7. **web 内置演示依赖本地 `.cache` 硬编码路径**：`omicsflow/web/app.py:262-263` 读取 `repo_root/.cache/gate_probe/dietswap_table.tsv` 与 `dietswap_obs.tsv`（`:301 builtin=amplicon_dietswap`），干净检出/客户环境若无该缓存会返回 400；建议改用 `omicsflow/datasets/demo` 或随包示例。
8. **RNA WGCNA 结果信息量低（非伪造）**：`8.WGCNA` 仅 2 个模块（turquoise/blue），`module_trait_correlation.tsv` 与 `W5_module_trait_heatmap` 的 r 均 ≈0.00（p≈0.994/0.998）。图/表真实，但建议在报告显式说明「本数据未检出与 treatment 显著相关的模块」，避免读者误以为 WGCNA 流程异常。
9. **rna3 未保留 run2 目录**：`gate_test_rna3/rnaseq_o19` 仅有 `run1`，gate_report 的 reproducibility PASS 只能通过 `worker_result.json` 与 rna2 对照间接核验；建议保留 run2 口径或输出内容哈希清单供独立复核。

---

## 7. 最终结论

- **未发现系统性凑数、伪造数字、伪造图表、模板复制或受限许可资产捆绑**；交付物整体数据真实、图表可读、manifest 路径与行列一致、统计结果与交付图一致，20 文件独立随机抽查 **20/20 PASS**。
- **无 P0 阻断项**。
- 但发现 **4 项 P1** 必须修正/更正后才能对外宣称或客户交付：
  1. `docs/PUBLIC_DATASET_SELFTEST.md` 把失败的 deep enrichment 写成「9 个分析族」并列出未交付的 WikiPathways/全部 6 基因集；实际 oneclick/deep_manifest 只有 8 family、enrichment=error、WikiPathways=0 文件。
  2. `omicsflow/spatial/pipeline.py:203` 非 gate 路径存在 `socket.create_connection(("omnipathdb.org", 443))` 运行期联网。
  3. airway `0.SupFile/oneclick/run_manifest.json` 泄露 `<repo>/...` 本地绝对路径。
  4. `docs/parity/multi_omics.csv` 5 行将仅合成验证/实际无法执行的 CCA/DIABLO/MOFA2/共识聚类标为「有」，且 `rnaseq.csv:30` PPI 在 0 边情况下标「有」；账本计数列大面积陈旧。
- 其余 P2（占位图重复计入图数、跨目录副本、ReadMe==result_tree、3 PNG 缺 PDF、固定时间戳、gate n_samples=24 表述、web 内置示例依赖本地缓存、WGCNA 低信息量、rna3 无 run2 留存）建议在下一轮一并清理，但不阻断交付。
- 本次审计未修改任何交付物/源码，仅新增本报告文件；未执行 git 提交。


---

## 修复记录（主 Agent 处置，2026-12-19）

- **P1-1 airway 文档夸大 deep 富集**：根因是 `rnaseq_enrichment_deep._figure_ora` 在“无重叠/无可检验基因集”诊断分支引用未传入的 `min_size`/`max_size`，导致 airway enrichment 报 `NameError` 被记为 error；已补齐参数并回归测试，重跑 airway 后 9 族全部 ok（enrichment 77 图/63 表），交付 1159 文件/399 图/320 表、123.4s，`docs/PUBLIC_DATASET_SELFTEST.md` 已按实跑更新。
- **P1-2 空间运行期联网**：移除 `omicsflow/spatial/pipeline.py` 的 `socket.create_connection(("omnipathdb.org", 443))` 探测及运行时网络调用路径，`_ligrec` 离线默认诚实 `not_run`（受配体分析由 `spatial/deep.py` 的 curated LR 离线模块承担）；空间 gate 重跑通过。
- **P1-3 绝对路径泄露**：`environment_info()["executable"]` 改为 `os.path.basename(sys.executable)`；重跑 airway 后扫描 `run_manifest.json` 等 0 处用户主目录路径，`executable=python`。
- **P1-4 账本夸大**：`docs/parity/multi_omics.csv` 中 CCA/WGCNA 多组学/MOFA2/DIABLO/共识聚类 5 行由「有」改「部分」并注明样本级方法仅在合成真值与 R 参考验证、公开 omt 交付为基因级一致性模式（诚实降级）；`docs/parity/rnaseq.csv` PPI 行改「部分」并注明 O19 空边真实输出；账本覆盖率仍 100%，六模态 `parity_check` 退出码 0。
- **P2（记录未改）**：账本 our_* 三列计数仍留 0/陈旧（覆盖判定不依赖它们，实测交付计数见 `PARITY_LEDGER.md §11`）；airway 多分类占位图、跨目录复算副本、代谢组 3 张无配对 PDF 等为真实副本/条件输出，未逐项消除。
