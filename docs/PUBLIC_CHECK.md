# 公开内容检查

日期 2026-12-25 · 分支 `publish-fix`（18 个待推送提交，`publish_guard.py` 结论：可推送）· 工作区 1161 个受版本控制的文件。检查对象：当前工作区与 `publish-fix` 的全部历史（63 个提交）。本地 `main` 含私有内容，不得公开。

| 项目 | 工作区 | 历史 | 说明 |
|---|---|---|---|
| 密钥、令牌、私钥 | 0 | 0 | 搜索 `sk-…`、`ghp_…`、`AKIA…`、`api_key=…`、`BEGIN … PRIVATE KEY` |
| 邮箱 | 0 | 0 | 搜索常见邮箱格式及 gmail/qq/163/126 |
| 本机用户目录 `/Users/<名>` | 0 | 0 次真实路径 | 历史中有 3 个提交的**文字说明**提到“扫描 `/Users/`”（`d2d4c95`、`ed20ec2`、`f27c4e6`），不是路径本身 |
| 外置盘路径 `/Volumes/OmicsEnv`、`/Volumes/Getea` | 15 处（8 个文件） | 15 行 | 是磁盘卷名，不含用户名。出现在 `docs/GATE1_FASTQ_EVIDENCE.md`、`docs/DATASET_PROVENANCE.md`、`scripts/omics_volume.py`、`scripts/env_task.sh`、`scripts/r_catalog.R`、`tests/test_volume.py`、`modules/neoantigen/neoagflow/frontend.py`（可由环境变量覆盖）等。保留：这些是作者本机环境的实测记录和默认值，换机器需要改环境变量或脚本顶部常量 |
| 作者姓名、GitHub 账号 | 有 | 有 | LICENSE 与 README 的署名“张宇航 / Zhang Yuhang”，仓库链接 `yuhangzhang068-afk/agent-crosscheck`：署名是有意公开 |
| 未发表数据 | 0 | — | 仓库内没有作者论文或课题组数据；文档里提到“未发表”均为“不读取未发表数据”的规则（`docs/AMPLICON_RULES.md`、`docs/ARCHITECTURE.md`） |
| 人源数据 | 公开数据衍生物 | 同 | `benchmark_pack/scrna_pbmc3k`（10x 公开 PBMC3k）、`benchmark_pack/spatial_dlpfc`（公开人脑 DLPFC）、`datasets/gse52778`（只含 8 行公开样本表，不含读段）。均为公开数据集的衍生结果，不含可识别个人信息；FASTQ、BAM、读段文件不入库（`.gitignore`）。一个测试夹具 `tests/fixtures/rnaseq_day1/…/WT_REP1.markdup.sorted.bam` 来自官方酵母测试数据 |
| 第三方数据许可 | 有一处未核实 | — | `docs/BENCHMARK_SCALE.md` 写明：nf-core 测试数据集（O19）底层实验数据的许可**未核实**；文件随 MIT 仓库分发。公开前可保留该说明，或把这份数据从 `benchmark_pack` 移出 |
| 私有交接文件 | 0 | 0 | `AUTHOR_FACTS.md`、`NEEDS_AUTHOR.md`、`HANDOFF*.md`、`PROGRESS.md` 等在 `.gitignore` 内，没有出现在历史中 |
| 提交说明里的占位字样 | — | 8 行 | 提交说明正文提到“占位夹具”“生物学解读占位”等，描述的是测试夹具与报告里供客户填写的段落，不是未完成的工作；不改写历史 |

## 发现的问题与处理

- 工作区：无需修改的泄露项。本次把长 README 移到 `docs/README_FULL.md`（修正了其中的相对链接），根目录 `README.md` 改为招聘方一页。
- 历史残留：无需处理的个人信息；`/Volumes/…` 卷名与上表“占位字样”两项留在历史中，不改写历史。
- 推送前仍需作者同意；本地 `main` 不得推送或公开。

## 作品集包装自检（2026-12-25）

| 项 | 结果与证据 |
|---|---|
| README 一句话与对象 | 有：首句写明给谁用、做什么 |
| 首屏图 | `docs/images/report_1.png`，来自真实运行的 demo 报告 |
| 干净目录打开 | `git clone --branch publish-fix` 到新目录后 `omicsflow demo` 6.4 秒跑通，`agent audit` 通过；在该克隆里跑全套单测 531 项，4 项失败已修（README 搬家后的测试路径、缺 Provenio 时的基线测试、一篇调研文稿的校验和），相关测试复跑通过 |
| 三栏与措辞 | README 有“已完成 / 范围之外 / 后续方向”；公开树的 Markdown 里不再出现“未完成、待补、待确认”（`docs/research/` 中引用原始任务清单的 TODO 字样已改为“任务清单”）；`docs/PUBLIC_CHECK.md` 里引用这些词的是检查说明本身 |
| 版本与说明 | 版本 0.3.0、更新日期、`CHANGELOG.md` 的 Unreleased 记录本次新增 |
| 内部过程文件 | 已从公开树移除：`docs/V2_ACCEPTANCE.md`、`T8_DOD.md`、`RED_TEAM_INDEPENDENT.md`、`GATE_REPORT.md`、`PARITY_LEDGER.md`、`FUSION_ARCHITECTURE.md`、`BORROW_RETRO.md`、`docs/readme_templates/PROGRESS_W1*.md`、`logs/borrow/`（58 个文件）。这些文件仍在 git 历史中，没有改写历史。`NEXT_ACTION`、`NEEDS_AUTHOR`、`PLAN`、`PROGRESS`、`DECISIONS` 本来就不入库 |
| 仍保留的、带“占位”字样的内容 | 测试夹具与规则文档里描述“不使用占位图”的句子，以及 `datasets/gate_registry.json` 里一条“待确认”备注（该 JSON 被验收脚本读取，未改） |
