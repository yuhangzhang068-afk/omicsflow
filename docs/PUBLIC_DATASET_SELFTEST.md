# 公开数据集一键交付自测记录（V2 Epic H3 / H5）

- 日期：2026-12-19（Asia/Shanghai）
- 目的：用真实公开小鼠/人 bulk RNA-seq 数据，从表达矩阵 + 在线 GEO 表型开始，一键生成完整交付包并实测耗时、图表数量与可复现性。
- 数据集：**GSE52778 / airway**（人支气管平滑肌细胞，地塞米松处理）
  - 表达矩阵：`airway` 包导出的 `airway_counts.tsv`（63,677 基因 × 8 样本，`gene_id`=Ensembl，`gene_name`=symbol，列名为 GSM）
  - 表型来源：`omicsflow geo fetch --gse GSE52778` 在线抓取 NCBI GEO series matrix（16 样本），一键流程按矩阵列自动过滤到 8 个匹配样本（`metadata_filtered_out=8`）
  - 设计：`treatment`，参考 `Untreated`，目标 `Dexamethasone`（4 vs 4），1 个对比 `treatment_Untreated_Dexamethasone`
- 运行命令（使用 `--geo GSE52778`、NPG 期刊色板与全部 6 个离线基因集）：

```bash
PYTHONPATH=. .venv-sc/bin/python -m omicsflow deliver \
  --matrix .cache/public_airway/airway_counts.tsv \
  --geo GSE52778 --group-column treatment \
  --reference Untreated --target Dexamethasone \
  --organism human --palette npg --name airway_gse52778 \
  --out .cache/public_airway/delivery_v2
```

- 结果（实测，2026-12-19 修复 enrichment 空查询诊断分支后重跑；经 `resource-guard run --label omicsflow-v2-airway-deliver --need-gb 4` 串行执行，rc=0，耗时 124.5s）：
  - 总耗时 **123.4 秒**（oneclick `total_seconds=123.4`，pipeline `121.46`）
  - 交付包 **1,159 个文件**、**399 张不同图**（PNG+PDF 同 stem 去重）、**320 张不同表**
  - 深度分析 9 个分析族全部 ok：**379 张图 / 310 张表**，其中 enrichment **77 图 / 63 表**（GO CC/MF/BP + Reactome + WikiPathways + Hallmark），其余为 QC/DE（92/44）、WGCNA（78/79）、通路活性（30/16）、TF 活性（28/17）、免疫（12/14）、临床（37/41）、ML（12/17）、整合（13/19）
  - 交付层级：`0.SupFile, 1.QC, 2.Mapping, 3.Quant, 4.Differential, 5.Enrichment, 6.Report, 8.WGCNA, 9.Advanced`，含 `6.Report/report.html`（中英双语）与 `00.ReadMe.html`
  - 记录文件：`0.SupFile/oneclick/{project.yaml,run_manifest.json,run.jsonl,geo.json,oneclick.json}`；其中 `geo.json` 记录 GSE52778 series matrix URL 与 16 样本设计推断，`oneclick.json` 记录 `palette=npg`、`gene_sets`（hallmark/go:cc/go:mf/go:bp/reactome/wikipathways）与样本过滤（`metadata_filtered_out=8`）
  - 路径脱敏：`run_manifest.json` 的 `environment.executable` 现记录为 `python`（不再写入本机绝对路径）；扫描 0 处 `/Users/` 或用户名泄露
  - 对 airborne delivery 运行 `scripts/parity_check.py --modality rnaseq`：**退出码 0**（文件/图/表均高于地板 709/300/150）
- 已知提示/限制（已写入交付日志与 QC）：
  - 输入计数矩阵有 30,208 个全零基因（`W_ALL_ZERO_GENES`），QC 状态 `warn`、可交付；报告保留说明
  - GSEA 排序统计存在重复值（25.02%，来自重复 gene symbol），排名按任意稳定顺序处理，已在日志提示
  - 本记录只证明公开数据集自测路径可跑通与计时；未对单个生物学结论做人工审阅
- 复现路径：本地 `.cache/public_airway/` 为本次公开数据缓存（不入库），可用 `omicsflow geo fetch --gse GSE52778 --out .cache/geo/GSE52778` 重新抓取表型；表达矩阵由公开 `airway` / GSE52778 数据导出。
