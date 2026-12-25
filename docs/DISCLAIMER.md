# 免责声明与已验证范围（DISCLAIMER）

> 版本：2026-12-18（T8 更新）。本文件是技术与范围说明，**不是法律意见**；对客户/合作方使用前需作者审阅确认（TODO 5.5 标 `[~]`）。
> 中文在前，English summary at the end.

## 1. 免责声明

- OmicsFlow 是本地运行的生物信息分析辅助软件，输出为**计算结果的整理与可复现交付**，不提供医疗、临床、诊断或治疗建议，也不生成生物学结论。
- 报告中的数值直接来自输入数据与上述开源算法；任何生物学解读必须由项目负责人结合实验背景、文献与验证实验自行判断。
- 数值核对（可选，agent-crosscheck）只验证“报告里写的数字与数据文件是否一致”，**不证明分析方法正确，也不证明生物学结论成立**。
- 分析结果的可靠性取决于输入数据质量、实验设计与参数选择；软件对因输入错误、模型假设不满足或超出已验证范围的使用不承担责任。
- 软件按仓库 `LICENSE` 分发；第三方组件的许可与限制见 `docs/THIRD_PARTY.md`。商业使用前请以该文件与商业许可审计结论为准。
- 默认本地离线处理：除用户显式执行 `omicsflow genesets fetch`（按需下载 GO BP）外，分析流程不联网；客户数据不应上传给任何外部服务或 AI（除非客户书面同意）。

## 2. 已验证范围（只列有实测证据的）

| 能力 | 证据 | 结论 |
|---|---|---|
| 输入校验层、交付目录、逐文件 sha256、可复现重跑 | `tests/`、`docs/RELEASE.md` | 已验证（单测与干净克隆） |
| RNA-seq 差异分析（PyDESeq2）合成已知真值 | `docs/KNOWN_TRUTH_RULES.md`、`docs/BENCHMARK_KNOWN_TRUTH.md` | 预登记标准 PASS（合成负二项，strong 召回 1.000、moderate 0.893、null FPR 0.0065） |
| RNA-seq 演示（SRP254919 top-1000）与规模（52,636 基因）一条命令 | `docs/BENCHMARK_SCALE.md`、`docs/BENCHMARK_DAY1.md` | 已实际运行；报告、交付与数值核对（24/24 VERIFIED）通过 |
| 富集分析（gseapy prerank，离线 MSigDB Hallmark / GO） | `tests/test_enrichment.py`、`docs/GENESETS.md` | 功能与离线运行已验证；**未**与外部 GSEA 实现做数值对照 |
| 16S 扩增子下游（过滤/CLR/α/β/PERMANOVA/PERMDISP/四方法共识/警示） | `docs/BENCHMARK_AMPLICON.md`、`docs/BENCHMARK_AMPLICON_VEGAN.md` | 合成已知真值 PASS；PERMANOVA/PERMDISP 与 R vegan 数值对照 PASS；与作者论文数字回归**未验证**（`[~]`） |
| 代谢组（插补/PQN/QC/线性与比值/PLS-DA/通路/图） | `docs/BENCHMARK_METABOLOMICS.md` | 合成已知真值 PASS；与 R `lm`、`impute::impute.knn`、手算 PQN 对照 PASS；与作者论文回归**未验证**（`[~]`） |
| 离线自检（socket 层拦截下完整 demo） | `docs/OFFLINE_CHECK.md`、`docs/offline_check.json` | PASS（仅 Python socket 层，非系统防火墙） |
| 报告：中英双语、方法学自动成文、证据支持摘要、免责声明 | `tests/test_report.py` | 已验证（模板渲染与测试） |

## 2.1 T7 新增模态已验证范围（2026-12-17）

| 能力 | 证据 | 结论 |
|---|---|---|
| 单细胞模拟真值（聚类 ARI、DE 召回/精确率） | `sc_simulated` gate：PASS，82/82 VERIFIED，24 图 | ARI 1.0；DE recall 1.0 / precision 0.9756；阈值未改 |
| 单细胞 PBMC3k（谱系 marker、注释、引擎对照） | `sc_pbmc3k` gate：通过含 **2 项偏差**，99/99 VERIFIED，21 图 | HVG overlap 1.0、cluster ARI vs R 0.7581 达标；marker Jaccard 中位数 0.2166 < 0.5、SingleR 逐细胞加权准确率 0.5619 < 0.85（簇级多数一致 0.9338 仅诊断）——如实标偏差，阈值未放宽 |
| 单细胞多样本整合与伪批量差异（Kang 2018 IFN-β，29,030 细胞） | `sc_pbmc_multi` gate：PASS，198/198 VERIFIED，25 图；单次 510.71 s ≤600 s，峰值 2503.4 MiB ≤12 GiB | 批次混合 0.9247→0.9295（达标）；伪批量 7 类细胞、8,922 显著；`W_MAD_ZERO_FALLBACK`、`W_LOW_REPLICATES` 保留；跨引擎对照未在 29k 细胞重复 R 全流程（仅 PBMC3k 做） |
| 空间 DLPFC（人工 6 层+WM 标注） | `sp_dlpfc` gate：PASS，32/32 VERIFIED，20 图；62.83 s / 1267.0 MiB | ARI 0.3547 ≥0.35；vs R BayesSpace ARI 0.3262 ≥0.30；SVG top100 重叠 0.77 ≥0.50；仅 1 张切片（151673，规则原建议 2–3 张，如实记录） |
| 空间小鼠脑 10x Visium | `sp_mouse_brain` gate：PASS，32/32 VERIFIED，20 图；30.94 s/1949.6 MiB | 解剖标志基因方向核对通过；无严格真值 |
| 空间模拟真值 | `sp_simulated` gate：PASS，32/32 VERIFIED，19 图 | ARI 0.9132；SVG recall 0.8269 / precision 0.8776；25.03 s/998.6 MiB |
| 空间去卷积 | — | **未验证**：三个数据集均未提供单细胞参考，流程在无参考时明确不做并写明 |
| 空间配体受体 | — | **仅探索性**：gate 确定性模式下固定 `not_run`（不访问网络）；独立运行尝试 OmniPath，结果不得作为生物学结论 |
| 旧 3 模态第二档模块与统一编号目录重排 | — | **范围之外**：见 `docs/DELIVERY_LAYOUT.md`（有 32 / 部分 4 / 无 17）；旧交付路径未改以保 4 个旧 gate 不回归 |
| 16S ALDEx2 方向修正后参考输出 | `benchmark_pack/amplicon_dietswap/reference_outputs/` 重新生成 | 共识阳性 70 个（修复前 15 个），方向一致 108（修复前 57）；旧数字不再沿用 |
| 本机 Web 工作台 | Playwright E2E：`tests/e2e/e2e_report.json` + `tests/e2e/screenshots/` | PBMC3k 子集上传→运行→21 图→zip SHA-256 通过；RNA-seq demo 18 图；16S 内置示例运行成功但图库 0 张（独立 CLI 未出图） |

未验证/不承诺：FASTQ→矩阵上游（CellRanger/STARsolo/nf-core）、Visium HD、Slide-seq、Docker 干净环境、Xenium/MERFISH、PICRUSt2、OPLS-DA、LEfSe/NMDS/UPGMA 等第二档模块、空间配体受体的生物学真实性、去卷积精度。

## 2.2 T8 新增已验证范围（2026-12-18）

| 能力 | 证据 | 结论 |
|---|---|---|
| 报告 v2（封面/目录/核对条/图版/方法附录/中英切换/A4 打印；页数与图数写封面） | `docs/REPORT_V2.md`、`tests/test_report.py`、报告冒烟 | 已验证（RNA-seq 双语模板 + scrna/spatial 共享渲染器；scrna/spatial 模板同日更新） |
| 离线交付浏览器（`00.ReadMe.html` / `result_tree.html` 目录树+图集+表格预览，file:// 双击可用） | `docs/DELIVERY_BROWSER.md`、`tests/test_deliver.py` | 已验证（无服务端/CDN/外部请求） |
| 图件主题 `omicsflow_plate`（R/Python 同一份 JSON 配置；分类/连续/发散色板、字体、线宽、面板字母、图注四行） | `docs/design/theme/omicsflow_plate.json`、`scripts/theme/omicsflow_plate.R`、`tests/test_theme.py` | 主题加载与图件重生成；各模态逐图核对见 `docs/screenshots/` 与 gate/报告 |
| 跨产品 Provenio 适配器契约 | `docs/PROVENIO_CONTRACT_REPORT.md` | 13 passed / 1 skipped（显式 skip 的 placeholder 用例） |
| 三客户演练（16S / bulk RNA-seq / 单细胞） | `docs/CLIENT_SCENARIOS.md`、`docs/client_scenarios_result.json` | 三场景全流程跑通并计时；16S 34/34、RNA-seq 24/24、scRNA 99/99 VERIFIED；RNA-seq 1 条 QC warn（全零基因）已如实记录 |
| 工程化与审计 | `docs/AUDIT_REPORT.md`、`docs/BACKUP_RESTORE_DRILL.md`、`OPERATIONS.md`、`docs/TESTING.md` | base 54 依赖 0 漏洞；sc 仅 pillow 76 条 advisory（已记录缓解/升级路径）；npm Vite/esbuild 为 dev-only 遗留；备份恢复逐文件 sha256 0 mismatch、MD5 0 bad |
| 借用优先硬指标 | `docs/BORROW_LEDGER.csv`、`docs/ARCHITECTURE_BORROW_AUDIT.md`、`docs/OWN_CODE_JUSTIFICATION.md`、`docs/BORROW_RETRO.md` | 123 调研/123 深评/49 冒烟/53 采用/28 承重/7 底座/2 Skill-MCP；`make check` 通过 |

**T8 仍未验证/不承诺**：旧 3 模态第二档模块与统一编号目录重排（E3，见 `docs/DELIVERY_LAYOUT.md`；做不到项写原因/路线图）；Web 端代谢组执行器未接入；16S 独立 CLI 无图库；图像交互图不覆盖全部模态；G2 视觉评审以最终截图复审为准；空间去卷积与配体受体仍为未验证/探索性。

## 3. 未验证 / 不纳入服务范围

- **引擎一致性（OP 2.3）**：PyDESeq2 vs R DESeq2/edgeR 在演示数据与规模数据上均**未达**预登记阈值（`docs/BENCHMARK_CONSISTENCY.md`，FAIL）。不对外宣称“不同引擎结果一致”。
- **上游测序流程**：nf-core/rnaseq（OP 2.1）与 nf-core/ampliseq / DADA2（OP 3.1）因 Docker 未获批准**未运行**，不纳入默认交付。
- **作者论文数字回归**：16S（OP 3.2）与代谢组（OP 4.2）的论文已知数字回归因不读取真实课题数据**未验证**，由 Claude 本机执行或待作者提供可公开汇总数字。
- **警示文案**：16S 低生物量/污染警示文案待作者审阅（OP 3.4 `[~]`）。
- **边界场景**：代谢组仅验证两组平衡、强效应、无批次/协变量、5% 缺失与单次模拟；多组 PLS-DA、真实零膨胀/批次效应、16S 真实 mock 与疾病样本未验证；扩增子四方法在稀疏零膨胀数据与每组 <5 样本下的表现未验证。
- **报告范围**：不包含临床诊断、治疗建议或生物学机理解读；不保证可用于监管申报。
- **商业化条款**：许可审计与商业化边界说明（OP 6.6/6.7）见 `docs/THIRD_PARTY.md` 与 `docs/COMMERCIAL_BOUNDARY.md`；最终法律条款由作者与对方确认，AI 不替代法务。

## 4. English summary

OmicsFlow is a local, offline-by-default analysis and reporting toolkit. Outputs are computed results and reproducible delivery artifacts, **not medical, clinical or diagnostic advice**, and the software generates no biological conclusions. The optional numeric self-check only confirms that numbers in the report agree with the delivered data files; it does not validate the analysis method or any biological claim. Validated scope is limited to what is listed in the table above with evidence (RNA-seq differential on synthetic known truth, demo and scale runs, 16S downstream synthetic truth + vegan numeric comparison, metabolomics synthetic truth + R reference comparisons, offline socket-blocked demo). Not validated: upstream nf-core/rnaseq or ampliseq/DADA2 containers (Docker not run), PyDESeq2 vs R DESeq2/edgeR consistency (pre-registered check FAILED), author-paper numeric regressions, real 16S/clinical/metabolomics datasets, and multi-group PLS-DA or batch/covariate handling in metabolomics. Licence terms for commercial use are audited in `docs/THIRD_PARTY.md` and summarised in `docs/COMMERCIAL_BOUNDARY.md`; legal terms must be confirmed by the author. This file has not yet been confirmed by the author (TODO 5.5 `[~]`).
