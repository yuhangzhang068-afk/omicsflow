# OmicsFlow V2 验收证据汇总（2026-12-19）

范围：`_briefs/windows/V2_03_omicsflow.md` Epic A–J。原则：只记录实际跑过的结果；未完成/残余项如实列出。

## 1. 闸门与地板（Epic A–G）

| 模态 gate 数据集 | 结果 | 单次/复现 (s) | 峰值 RSS | 交付 文件/图/表 | parity |
|---|---|---:|---:|---|---:|
| `rnaseq_o19` | 通过（双跑哈希一致） | 217.61 / —（预算 240s） | 2.68 GiB（预算 4GiB） | 1007 / 349 / 264 | 0 |
| `amplicon_dietswap` | 通过 | ~64（预算 120s） | <4GiB | 437 / 113 / 166 | 0 |
| `metabolomics_nutrimouse` | 通过 | ~40（预算 60s） | <1GiB | 336 / 104 / 89 | 0 |
| `sc_pbmc3k` | 通过（沿用 2 项既有偏差） | 41.48 / 33.97（预算 120s） | 2.1 GiB | 368 / 117 / 104 | 0 |
| `sp_dlpfc` | 通过 | 49.36 / 36.33（预算 120s） | 3.87 GiB（接近上限） | 324 / 98 / 84 | 0 |

六模态账本覆盖均 100%（允许部分项；无 0 覆盖必需项）；详见 `docs/PARITY_LEDGER.md §11`、`docs/parity/*.csv`。公开数据 GSE52778/airway 一键交付 123.4s，1159 文件/399 图/320 表，9 个深度分析族 ok，详见 `docs/PUBLIC_DATASET_SELFTEST.md`。

## 2. 报告、主题与 UI（Epic I/J1–J3）

- 报告层：每族代表图（≤16 张）含 caption/how_to/method/params；表索引附说明；关键发现模板化并给出中英字段（不再由大模型编数字）；支持 `--palette`（default/NPG/Lancet/JAMA）与 `--gene-sets` 选择并进入项目指纹重生成。
- UI：独立盲评 `docs/design/REVIEW_V2_BLIND.md`（68 张截图）G2 PASS（全部页面七项≥4）、G3-V2 PASS；03b P1 中向导断词等已修；模态报告模板统一为残余项（见 §5）。
- `NEEDS_AUTHOR.md` 已记录 KEGG/CIBERSORT 默认关闭与启用条件；J4 借用台账核实见 `d8635a8`（139 行，borrow_check full 通过）。

## 3. J6 工程化加固（实测）

| 项 | 结果 | 证据 |
|---|---|---|
| 全量测试 ×3 | 3 次均 rc=0，`Ran 439 tests`，`OK (skipped=14)`；J1 收尾后复跑耗时 489.73s / 497.24s / 436.71s（此前基线 478.8s / 489.2s / 402.8s 同样全绿） | `.cache/fulltest_final_pass{1,2,3}.log`；基础 `.venv` 跳过 14 项可选重型依赖（statsmodels/scanpy 等）真值测试，完整分析环境 `.venv-sc` 中对应测试可运行并通过 |
| 干净克隆 ×2 | J1 收尾后 2 次均通过：520.33s / 530.50s（unittest `OK (skipped=20)`，precommit ok；此前基线 509.5s / 527.05s） | `docs/CLEAN_CLONE_DRILL.md`、`.cache/clean_clone_final.log` |
| 30 分钟压力（Web soak） | 通过：1923.9s（32.0 min），1152 次只读请求，HTTP 错误 0，服务存活；RSS 首段 52.70 MiB → 末段 34.85 MiB（-33.87%） | `docs/STRESS_TEST.md` |
| 红队与反凑数独立抽查 | 20 文件随机抽样 **20/20 PASS**；全包扫描无 P0（无凑数/伪造/受限资产捆绑）；4 项 P1 已修复并回归验证 | `docs/design/REDTEAM_V2_CHECK.md` 及文末修复记录 |
| resource-guard 串行 | airway 一键交付经 `resource-guard run --label omicsflow-v2-airway-deliver --need-gb 4` 执行 rc=0（124.5s） | `docs/RESOURCE_GUARD_V2.md` |
| `make check` | 通过（precommit / release / borrow / parity self-test） | 本次执行 `make check: OK` |

## 4. 红队 P1 修复回执

1. 富集“空查询/无重叠”诊断分支 `min_size` 未定义 → 修复并加参数传递；airway 重跑 enrichment=ok（77 图/63 表），9 族全部 ok。
2. `spatial/pipeline.py` 运行期 OmniPath socket 探测 → 移除联网路径，离线默认诚实 `not_run`（curated LR 由 spatial deep 离线模块承担）。
3. `run_manifest.json` 泄露绝对 Python 路径 → `environment.executable` 改为 basename；airway 重跑扫描 0 处。
4. 多组学账本 5 行与 rnaseq PPI 行夸大 → 改为“部分”并逐行写明限制；覆盖率仍 100%。

## 5. 残余/未完成（诚实声明）

- **J1 / J6 已清零**：三项盲评 P1（六模态报告统一壳、1440 卡片 3+2 无断词、390 表格右侧留白）已修复并重拍 54 张设计截图 + 6 张模态截图 + 接触表；证据见 `docs/design/J1_CLOSURE.md`；全量测试×3、干净克隆×2 在 J1 收尾提交后复跑通过，ROADMAP J1/J6 标 `[x]`。
- **P2 视觉/交付细节**：原盲评 P2（归档树桌面端重复、辅助字号偏小、图版 A 角标外置、run 页阶段反馈、390 查看器留白）未逐项重构；本次未再做独立二次盲评，以上均如实保留在 `docs/design/REVIEW_V2_BLIND.md`。
- 账本 `our_files/figures/tables` 三列未逐行回填实测计数（以 `PARITY_LEDGER.md §11` 总表为准）。
- scRNA/空间 CNV、受配体、去卷积等为诚实降级/探索性实现，不冒充完整 CellPhoneDB/inferCNV/cell2location。
- 未 push、未部署、未注册任何外部账号。
