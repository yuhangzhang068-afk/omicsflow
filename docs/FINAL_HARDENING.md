# T8-E6 加固轮记录（最终提交前后实测）

- 日期：2026-12-18 晚 · 版本 0.3.0
- 范围：全量测试连续 3 遍、30 分钟 Web soak、红队探针、干净克隆 2 次、G2 独立盲评、gate 全量 10 数据集。

## 1. 全量测试连续 3 遍

命令：`PYTHONPATH=. .venv/bin/python -m unittest discover -s tests`

| 轮次 | 结果 | 耗时 | 备注 |
|---|---|---:|---|
| 第 1 遍 | `Ran 327 tests ... OK (skipped=1)` | 521.36 s | 与 gate 并发运行，受共享机器负载影响偏慢 |
| 第 2 遍 | `Ran 327 tests ... OK (skipped=1)` | 401.43 s | 与 gate 并发运行 |
| 第 3 遍 | `Ran 327 tests ... OK (skipped=1)` | 275.05 s | 无 gate 并发 |

三遍均 0 失败；skipped=1 为显式跳过的 Provenio placeholder 契约用例（见 `docs/PROVENIO_CONTRACT_REPORT.md`）。

## 2. 30 分钟 Web soak

- 命令：`PYTHONPATH=. .venv-sc/bin/python scripts/stress_web.py --minutes 30 --interval 10`
- 结果：见 `docs/STRESS_TEST.md`——时长 1802.3 s（30.0 min），1074 轮 × 6 个只读端点，HTTP 错误 0，RSS 首段均值 38.51 MiB → 末段 29.60 MiB（-23.11%），服务存活，**通过**。

## 3. 红队与 10 条出丑点

- `PYTHONPATH=. .venv-sc/bin/python scripts/red_team_checks.py` → **22/22 PASS**，结果 `docs/red_team_result.json`；覆盖 CLI 错误卫生、上传边界/穿越、路径穿越、取消语义、HTML 注入、回环边界。
- 评审提纲与 10 条出丑点保留在 `docs/RED_TEAM.md` §2，逐条写明现状/处理与剩余边界。

## 4. G2 独立盲评

- 第四轮（只看截图）不通过 → 本轮按 P0→P1 返修（gate 报告纸感体系、受控簇色板、10 条 P1、移动端截图脚本缺陷）并重拍全部截图。
- 第五轮（新派独立评审子 Agent，只看截图）**PASS**：工作台 9 页 + 6 模态报告页七项均 ≥4，禁止项未见/通过；过程与评分摘要见 `docs/design/REVIEW.md` G2 第五轮、`REVIEW_LOG.md`。

## 5. gate 全量 10 数据集

- `gate_report.md/json`（根与 `docs/GATE_REPORT.*` 同步）：**通过 10/10**，含偏差通过 2 个（`rnaseq_o19` 1 项、`sc_pbmc3k` 2 项，预登记阈值未放宽）；crosscheck 6 模态合计 `refuted=0`；`sc_pbmc_multi` 198/198、单次耗时 426.75 s（预算 600 s）。
- 说明（如实）：共享机器上有其他并行任务，第二阶段全量 gate 在 `sc_pbmc_multi` 单次耗时超过预算（>600 s）后中止；最终报告由同一提交的 10 个数据集 worker 结果合并生成，其中 `sc_pbmc_multi` 为负载回落后单独重跑通过（426.75 s）、`sp_mouse_brain`/`sc_pbmc3k` 为报告版式修正后重跑通过。未修改预算或任何预登记标准。

## 6. 干净克隆 2 次

- 被测提交：`46e33e9`。`scripts/clean_clone_drill.py` 实测 2 次均 **通过**（306.39 s / 307.78 s）：全新 `git clone` → Python 3.13 venv → `requirements.lock --require-hashes` → editable install → `precommit_check: ok` → 全量 `unittest discover` `Ran 327 tests ... OK (skipped=7)`（全新克隆环境无 `.cache`/crosscheck 目录，7 项显式跳过）。详表 `docs/CLEAN_CLONE_DRILL.md`。
- 首次尝试（前任窗口）因 `docs/CLEAN_CLONE_DRILL.md` 未提交且 `uv pip install -e .` 失败记为失败；本轮先修复该记录文件的绝对路径，再在最终提交上实测两次。

## 7. 依赖与许可

- `pip-audit`：`requirements.lock` 55 依赖 0 漏洞；`requirements-sc.lock` 165 依赖仅 `pillow==11.3.0` 76 条 advisory（已记录缓解与升级路径）；`npm audit`：2 条（`vite` critical、`esbuild` moderate，均为 devDependencies 构建工具链，仅本机构建、生产只托管 `web/dist/`），记录于 `docs/AUDIT_REPORT.md`。
- 许可证与第三方清单：`LICENSE`、`THIRD_PARTY_LICENSES.md`；作者签字项见 `NEEDS_AUTHOR.md`（法务/品牌/云 3 项）。
