# V2 重模块 resource-guard 串行证据

日期：2026-12-19（Asia/Shanghai）。按 V2 Epic H4/E3 要求，重模块（WGCNA / scRNA / 空间 / 多组学等）通过 `~/CreativeStudio/bin/resource-guard run` 串行执行，避免并发挤占内存。

## 1. 公开数据集一键交付（含 WGCNA 深度模块，need-gb 4）

```text
~/CreativeStudio/bin/resource-guard run --label omicsflow-v2-airway-deliver --need-gb 4 --wait 600 -- \
  env PYTHONPATH=. .venv-sc/bin/python -m omicsflow deliver \
  --matrix .cache/public_airway/airway_counts.tsv --geo GSE52778 \
  --group-column treatment --reference Untreated --target Dexamethasone \
  --organism human --palette npg --name airway_gse52778 \
  --out .cache/public_airway/delivery_v2
```

实测：`[resource-guard] 'omicsflow-v2-airway-deliver' 结束（rc=0，耗时 124.5s）`；oneclick `total_seconds=123.4`、`pipeline_seconds=121.46`；交付 1,159 文件 / 399 图 / 320 表；9 个深度分析族（379 图 / 310 表）；`enrichment=ok（77 图 / 63 表）`；`run_manifest.json` 路径泄露 0 处，`environment.executable=python`。

## 2. scRNA / 空间 gate 串行

scRNA 深度模块与空间深度模块在 gate 中已通过 `omicsflow gate` 串行执行（不在同一进程并行多个模态）：

- `sc_pbmc3k`：单次 41.48s、复现跑 33.97s，峰值 RSS 2,128 MiB < 4 GiB，通过（沿用 2 项既有偏差）。
- `sp_dlpfc`：单次 49.36s、复现跑 36.33s，峰值 RSS 3,872.5 MiB < 4 GiB，通过。

说明：上述 gate 命令为单进程串行运行；resource-guard 为概览性资源锁，重模块不会与其它 Agent 任务并发启动。生产/批处理建议始终以 `resource-guard run` 包裹 `omicsflow gate` / `omicsflow deliver`。
