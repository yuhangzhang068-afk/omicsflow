# 报价模型校准记录（E5）

模型位置：`omicsflow/commercial.py`（`ANALYSES`、`LABOR_HOURS`、`COMPLEXITY`、`DEFAULT_HOUR_RATE`），命令行 `omicsflow quote --samples N --analyses a,b --complexity standard|basic|complex [--hours N] [--rates-json f] [--out f]`。默认费率为**示例费率**（非市场定价），可按合同用 `--rates-json` 覆盖；工时仅作透明估算，不是排期承诺。

## 1. 当前参数

| 分析 | 基础费 CNY | 每样本 CNY | 基础工时 h | 每样本工时 h | 样本口径 / 假设 |
|---|---:|---:|---:|---:|---|
| rnaseq | 1500 | 60 | 4.0 | 0.25 | 样本表行数；已给定 counts、不含上游 |
| enrichment | 800 | 0 | 2.0 | 0 | Hallmark/GO 离线 GMT；KEGG 需客户自备 |
| amplicon | 1200 | 90 | 4.0 | 0.15 | 样本表行数；含 R 四种 DA；不含 DADA2 上游 |
| metabolomics | 1500 | 80 | 4.0 | 0.25 | 样本表行数；需客户提供比值/通路表 |
| scrna | 4500 | 350 | 10.0 | 0.75 | 生物学样本数（非细胞数），含 ≤5 万细胞 |
| spatial | 4500 | 0 | 10.0 | 2.0 | 切片数；仅 Visium spot 级，去卷积需参考 |

复杂度系数：basic 0.8 / standard 1.0 / complex 1.5；专家小时费率默认 500 CNY/h；`--hours` 可显式追加专家工时。金额 = `round((base + per_sample×n) × complexity + extra_hours×hour_rate, 2)`；工时 = `(base_hours + per_sample_hours×n) × complexity + extra_hours`。

## 2. 三客户场景实测校准（2026-12-18，公开数据，本机）

| 场景 | 样本口径 | 实测墙钟 | 模型工时 | 模型报价（standard） | 校准判断 |
|---|---|---:|---:|---:|---|
| 16S dietswap | 222 样本 | 58.1 s（gate 含复现/参考/打包） | 37.3 h | 21,180 CNY | 机时远小于人时；样本量大时人工/沟通/核对占主导，模型合理但 222 样本的 0.15 h/样本可能偏低（数据清理与答疑另计），建议合同用 basic/standard 按实际另议 |
| bulk RNA-seq o19 | 12 样本 | 56.2 s（init 0.7 + run 55.5） | 7.0 h | 2,220 CNY | 机时 ~1 min；人时主要为输入确认/QC 解释/交付答疑，7 h 合理 |
| 单细胞 PBMC3k | 1 donor（2564 细胞） | 51.2 s（独立 CLI，21 图，99 主张） | 10.75 h | 4,850 CNY | 10.75 h 覆盖专家审阅与交付沟通；>5 万细胞或多样本应升 complex（×1.5） |

重跑脚本：`scripts/gate/client_scenarios.py`；明细 `docs/client_scenarios_result.json`。

## 3. 机时成本参考（不以机时定价）

| 操作 | 实测/预算 | 备注 |
|---|---:|---|
| `sc_pbmc3k` gate 单次 | 33.1 s / 1405 MiB | 预算 ≤120 s / 4 GiB |
| `sc_simulated` gate 单次 | 45.7 s / 1346 MiB | 预算 ≤120 s / 4 GiB |
| `sc_pbmc_multi` gate 单次 | 510.7 s / 2503 MiB（另一记录 606.0 s 含并发） | 预算 ≤600 s；并发可致超时，报价/排期避免并行大任务 |
| `sp_dlpfc` / `sp_mouse_brain` / `sp_simulated` | 62.8 s / 30.9 s / 25.0 s | 预算见 `docs/SC_SPATIAL_RULES.md` |
| `rnaseq_o19` gate 单次 | 132.4 s / 2134 MiB | 含参考实现与复现 |
| `amplicon_dietswap` gate 单次 | 26.4 s / 534 MiB | R 四方法 + vegan 参考 |
| `metabolomics_nutrimouse` gate 单次 | 14.2 s / 418 MiB | |
| 客户演练三场景 | 58.1 / 56.2 / 51.2 s | 见上表 |

## 4. 变更规则

- 新增分析类型（如空间去卷积、完整细胞通讯）先完成预登记/验证再加费率；未验证项目不得报价。
- 样本量超过单细胞 5 万细胞/10 万细胞、空间多切片、多组学联合分析按 complex 或单独评估。
- 费率变更写 `CHANGELOG.md` 并更新本表；旧合同按签署时费率执行。
