# 三客户场景演练记录（16S / bulk RNA-seq / 单细胞）

公开数据、本机真实 CLI 运行；结果 JSON：`docs/client_scenarios_result.json`。
重跑：`PYTHONPATH=. .venv-sc/bin/python scripts/gate/client_scenarios.py`（工作目录 `.cache/client_scenarios/`）。

| 场景 | 输入 | 交付包文件 | 报告 | 数值核对 | 墙钟 (s) | 报价 | 结果 |
|---|---|---:|---|---|---:|---:|---|
| 16s | client_16s | 79 | `6.Report/report.html` | 34/34 VERIFIED / 0 REFUTED | 58.052 | 21180.0 CNY | 通过 |
| rnaseq | rnaseq_o19 | 71 | `6.Report/report.html` | 24/24 VERIFIED / 0 REFUTED | 56.229 | 2220.0 CNY | 通过 |
| scrna | sc_pbmc3k | 100 | `report.html` | 99/99 VERIFIED / 0 REFUTED | 51.19 | 4850.0 CNY | 通过 |

## 卡点与限制

- 无阻塞项；限制：16S 独立 `omicsflow amplicon` 输出仍非诺禾编号目录，本演练用 `gate` 客户注册表入口生成编号交付包；单细胞未在客户演练中跑 R 参考对照。

## 每个场景的一页纸与报价

- `16s`：`.cache/client_scenarios/16s/onepager.md`
- `rnaseq`：`.cache/client_scenarios/rnaseq/onepager.md`
- `scrna`：`.cache/client_scenarios/scrna/onepager.md`
