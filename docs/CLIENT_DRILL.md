# 客户交付全流程演练（CLIENT DRILL）

本演练模拟真实客户交付链路：**收到合同 → 填接收清单 → 校验数据 → gate 流程 → 生成交付包与方法学段落 → 数据销毁记录**。
只使用 `datasets/gate_registry.json` 已登记的公开数据（`metabolomics_nutrimouse`，mixOmics 自带 nutrimouse 示例），**不读取任何客户或课题组真实数据**。

- 演练日期：2026-12-16
- OmicsFlow：0.2.0
- 一键脚本：`scripts/gate/client_drill.py`
- 结果记录：`docs/client_drill_result.json`
- 重跑：`python scripts/gate/client_drill.py`（工作目录 `.cache/client_drill/`，不写入仓库跟踪数据）

## 演练步骤与实测耗时

| 步骤 | 做了什么 | 证据/产物（演练工作目录） | 实测耗时 (s) |
|---|---|---|---:|
| 1. 合同模板 | 生成 5 份商务模板（接收清单、范围声明、交付清单、变更记录、销毁记录） | `templates/` | 0.00 |
| 2. 接收清单 | 客户名、项目名填入 `01_intake_checklist.md`，逐项勾选并补充公开数据说明 | `01_intake_checklist_filled.md` | 0.00 |
| 3. 接收与校验 | 复制公开输入 `table.tsv`（21 特征 × 40 样本）与 `observations.tsv`；校验样本 ID 唯一、样本与矩阵列一致、数值非负、分组 wt=20/ppar=20；记录 sha256 | `received_manifest.json` | 0.00 |
| 4. gate 流程 | 调用 `run_gate` 运行 `metabolomics_nutrimouse` worker：输入校验→QC→分析→交付包→中英报告→crosscheck→R lm 参考对照→复现检查→预算 | `gate_report.md/json`、`gate/metabolomics_nutrimouse/` | 7.93 |
| 5. 交付包与方法学 | 复制交付包（45 个文件），确认中英报告都含自动生成的“方法与软件版本”段落；用真实交付包文件与 sha256 渲染交付清单模板 | `delivery_package/`、`03_delivery_manifest_filled.md` | 0.01 |
| 6. 数据销毁记录 | 对接收工作副本 2 个文件计算销毁前 sha256 后删除；写入销毁记录并确认删除；交付包副本按合同保留（仅含公开数据） | `05_data_destruction_record_filled.md` | 0.00 |
| **合计** | 脚本总墙钟约 8.2 秒（含启动开销） | `drill_timings.json` | **7.94** |

本次演练 `gate` 退出码 0：1/1 数据集通过，数值核对 REFUTED=0，参考对照（R lm 最大差约 4.8e-7）与复现检查均通过；无阻塞项。

## 卡点与注意事项

1. **复现第二次运行目录**：`gate` 在两次运行完全一致时会自动删除 `run2` 目录，因此销毁记录中 `run2` 显示“无”。这不是遗漏；若复现不一致，`run2` 会保留供排查。
2. **接收清单不能自动从数据生成**：`templates` 模板只提供固定字段，客户/项目/分组等由交接时人工或脚本填入；演练脚本用替换方式完成，没有夸大自动化程度。
3. **R 依赖需要本机存在**：演练依赖本机 Rscript 与 mixOmics；干净机器需先按环境锁还原（本演练不联网）。
4. **交付包保留边界**：交付包 `0.SupFile/inputs/` 含输入副本（本次为公开数据）；销毁记录明确区分“接收工作副本已删除”与“交付包按合同保留”，没有声称删除了全部副本。
5. **耗时含义**：7.93 秒是代谢组 gate 完整链路耗时（含两次分析、交叉核对与参考对照）；其他模态的耗时见 `gate_report.md` 或 `docs/GATE_REPORT.md`。
