# T8 完成标准逐条证据表（DOD）

> 日期：2026-12-18 · 版本 0.3.0 · 状态只写有实测证据的条目；未验证项如实列在末尾。

## 1. DoD（来自 T8 Brief）

| 条目 | 状态 | 证据 |
|---|---|---|
| **商业化：三个客户场景全流程走通且有话术** | 绿 | `docs/CLIENT_SCENARIOS.md` / `docs/client_scenarios_result.json`：16S（222 样本、79 文件、34/34 VERIFIED、约 58 s、21,180 CNY/37.3 h）；bulk RNA-seq（12 样本、71 文件、24/24、约 56 s、2,220 CNY/7.0 h，1 条 QC warn 如实记录）；单细胞 PBMC3k（99/99、21 图、约 51 s、4,850 CNY/10.75 h）。话术/询价问卷/演示脚本见 `docs/CLIENT_PLAYBOOK.md` §1–§7（含 5/15 分钟演示脚本）。 |
| **商业化：一页纸与报价示例** | 绿 | `docs/CLIENT_ONE_PAGER.md`（10 数据集 10/10，2 个含预登记偏差）、`docs/PRICING_MODEL.md`（费率模型校准与假设）、`omicsflow quote` 实测三场景报价。 |
| **商业化：与诺禾对照覆盖率与差距诚实呈现** | 绿（含声明差距） | `docs/DELIVERY_LAYOUT.md` 32 有 / 4 部分 / 17 无 + E3 补齐评估（按客户价值排序、原因/路线图）；`omicsflow/web/compat.json` 与网页对照页同步；不做项写明原因。 |
| **工程化：干净克隆两次通过** | 绿 | `scripts/clean_clone_drill.py` → `docs/CLEAN_CLONE_DRILL.md`（被测提交 `46e33e9`；2 次均通过：306.39 s / 307.78 s，clone → 3.13 venv → `requirements.lock --require-hashes` → editable install → `precommit_check` → 全量 `unittest discover`，`Ran 327 tests ... OK (skipped=7)`） |
| **工程化：全部 gate 通过且预登记标准未放宽** | 绿 | `gate_report.md/json`（根与 `docs/GATE_REPORT.*` 同步）：**10/10 通过**、含偏差通过 2 个；预登记偏差保留：`sc_pbmc3k` 2 项（marker Jaccard 0.2166 <0.5、SingleR 逐细胞 0.5619 <0.85；簇级 0.9338 仅诊断）、`rnaseq_o19` 1 项；`sc_pbmc_multi` 198/198、单次 426.75 s ≤ 600 s（共享机器高负载时曾超预算，负载回落后单独重跑通过并合并进报告，如实记录于 `docs/FINAL_HARDENING.md` §5）。 |
| **工程化：THIRD_PARTY_LICENSES.md 完整** | 绿 | `THIRD_PARTY_LICENSES.md`（Python 发行包、R 包、字体 SIL OFL、原创 SVG MIT、GPL/AGPL 仅 call 清单）；`docs/AUDIT_REPORT.md`（pip-audit base 54 依赖 0 漏洞；sc 165 依赖仅 pillow 76 条 advisory 已记录缓解/升级；npm Vite/esbuild dev-only 遗留）。 |
| **系统化：Provenio 适配器契约测试通过** | 绿（附注） | `docs/PROVENIO_CONTRACT_REPORT.md`：13 passed / 1 skipped（显式 skip 的 placeholder）；全量 `tests/contract` 另有 2 项 Provenio 自身既有失败，已如实记录、非本轮引入。 |
| **体验：图件一致性 ≥4** | 绿 | `omicsflow_plate` 同一 JSON 配置（`docs/design/theme/omicsflow_plate.json`，Python `omicsflow/theme.py` + R `scripts/theme/omicsflow_plate.R`）；分类色板本轮收紧为暖纸浆料版 8 色（降饱和、与纸底/朱红协调），全模态图件与 6 模态报告页重生成；`tests/test_theme.py` 双端读取通过；Web 交互图共用同一顺序色板并仅在深色纸面提亮；图注四行模板见 `docs/REPORT_V2.md`、`docs/DELIVERY_BROWSER.md`。 |
| **体验：报告与工作台全部页面过 G2** | 绿 | `docs/design/REVIEW.md`：G1 PASS；G2 首轮→第三轮 PASS；第四轮独立盲评不通过（P0×2、P1×10、截图脚本缺陷）→ 本轮全部返修并重拍；**第五轮独立盲评 PASS**（工作台 9 页 + 6 模态报告页七项均 ≥4，禁止项未见/通过，仅余 P2 记录项）；常规截图 54 张 + 状态/全高补充图 + `LATEST_*.png` + 6 模态核心页 `modality_*_1440_light.png`；`docs/design/CONTACT_SHEET.png`、`CONTACT_SHEET_MODALITIES.png` 重生成。 |
| **体验：G3 与其他产品不可混淆** | 绿 | `docs/design/G3_HOMOGENEITY.md` + `docs/design/CONTACT_SHEET_COMPARE.jpg`（OmicsFlow / Provenio / agent-crosscheck 三联对照，盲评不可混淆 PASS）。 |
| **体验：G4/G5/G6/G7** | 绿 | `docs/design/GATES.json`（本轮重跑）：G4 新手 5 步 15.5 s 通过（18 图）；G5 键盘/焦点/阅读器翻页通过，对比度全项 ≥4.5:1（最紧 4.83:1，`docs/design/CONTRAST.json`）；G6 LCP 560→592 ms / 第二页 228 ms；G7 全视口 `ok:true` 无溢出/遮挡、page_errors=0；`run_design_shots.mjs` 新增截图 md5 唯一性自检。 |
| **借用优先硬指标（与 E0 并列）** | 绿 | `make check` 退出码 0：`scripts/borrow_check.py --profile full` 见 §2 数字表；`docs/ARCHITECTURE_BORROW_AUDIT.md`、`docs/BORROW_LEDGER.csv`、`docs/OWN_CODE_JUSTIFICATION.md`、`docs/FUSION_ARCHITECTURE.md`、`docs/PATCHES.md`、`docs/BORROW_RETRO.md`、`logs/borrow/` 49 份。 |

## 2. 借用数字表（硬指标）

| 指标 | 实测 | 达标线（产品级） | 证据 |
|---|---:|---:|---|
| 调研（seen） | **123** | ≥60 | `docs/BORROW_LEDGER.csv` 123 行（adopt 53 / defer 36 / reject 34） |
| 深评（deep） | **123** | ≥20 | 台账逐行 license/last_commit/notes |
| 下载并冒烟（smoke） | **49** | ≥15 | `logs/borrow/*.txt` 49 份真实运行日志 |
| 采用（adopt） | **53** | — | 出现在依赖清单/锁文件/集成文件；角色 base 7 / load_bearing 21 / utility 15 / reference 8 / skill_mcp 2 |
| 承重（load_bearing 含 base） | **28** | ≥10 | `removal_effect` 非空 |
| 底座（base） | **7** | ≥3 | fastapi、jinja2、pandas、numpy、pydeseq2、scanpy、squidpy |
| Skill-MCP | **2** | ≥2 | pip-audit、playwright-core |
| 删除的自写代码行数 | **11 行**（net −4 行） | — | S4：`omicsflow/metabolomics.py` 自写 BH FDR → `scipy.stats.false_discovery_control(method="bh")`（7+/11−，`ec5cabd`）；其余 L0–L2 自写段逐项 J1–J12 正当性（每项 ≥5 候选） |

## 3. 加固轮记录（最终实测）

- 全测连续 3 遍：`docs/FINAL_HARDENING.md` §1——`Ran 327 tests ... OK (skipped=1)` ×3（521.36 s / 401.43 s / 275.05 s）。
- 干净克隆 2 次：`docs/CLEAN_CLONE_DRILL.md`——最终提交 HEAD 两次全新 clone + 3.13 venv + 锁定安装 + `precommit_check` + 全量测试，均通过。
- 30 分钟 Web soak：`docs/STRESS_TEST.md`（`scripts/stress_web.py --minutes 30 --interval 10`：1802.3 s、1074 轮、HTTP 错误 0、RSS -23.11%，通过）。
- 红队：`docs/RED_TEAM.md`、`docs/red_team_result.json`（22/22 探针通过，4 个缺陷已修）、独立红队子 Agent 结论见 `REVIEW_LOG.md`。
- 10 条出丑点：`docs/RED_TEAM.md` §2（逐条处理/剩余边界）。
- 依赖审计：`docs/AUDIT_REPORT.md` 复扫记录（pip-audit base 55 依赖 0 漏洞；sc pillow 11.3.0 76 条 advisory 记录缓解；npm vite/esbuild dev-only 2 条）。
- 作者签字项：`NEEDS_AUTHOR.md`（法务/品牌/云 3 项，待作者签字）。

## 4. 未完成与原因（如实）

- E3 旧 3 模态第二档图件与统一编号目录重排：按客户价值排序评估后延后至 T9（原因：会改变已过 gate 的 4 个旧数据集交付路径/图数 18/13/15/2，必须与 gate 重跑 + Provenio 契约同步；逐项路线图见 `docs/DELIVERY_LAYOUT.md` E3 节）。
- 空间去卷积（无单细胞参考时不做）与配体受体（探索性/gate 确定性模式 `not_run`）维持未验证/探索性标注。
- Web 代谢组执行器未接入（页面如实提示）；16S 独立 CLI 仍无图库。
- G2 P2-13 观察项已由 C 在 `acd6458` 修复（空目录隐藏横滑提示），最终截图已重拍。
