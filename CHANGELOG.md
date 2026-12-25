# 变更记录（CHANGELOG）

格式参考 [Keep a Changelog](https://keepachangelog.com/zh-CN/1.1.0/)，版本号遵循语义化版本（主.次.修订）。
版本号的唯一来源是 `omicsflow/__init__.py` 的 `__version__`，`pyproject.toml` 动态读取它；发版前运行
`python scripts/release_check.py` 核对版本号、本文件与安装元数据三处一致（流程见 `docs/RELEASE.md`）。

## [Unreleased]

- 新增 `omicsflow agent`（plan / run / custom / audit）：分析前拦截混杂与伪重复、分析后独立回查方向与数字。
- 新增 FASTQ 入口（fastp → salmon → 差异分析）、`--batch-column`、`--align` 比对层（STAR / rMATS / bcftools，真实数据端到端未跑）。
- 修正网页“内置公开示例”的设计文字；缺少 web 依赖时给出安装提示。

## [0.3.0] - 2026-12-18

### T8：视觉/图件主题统一 + 客户级打磨 + 借用优先硬指标

- **视觉与图件主题**：网页工作台按 `01_UI_DOCTRINE_V2.md` 重做（期刊编辑部风：向导长卷、图版墙、交付目录浏览器、对照页、运行页；原创 35 个 SVG 图标；原生控件全部重绘；自托管 OFL 字体）；图件主题 `omicsflow_plate`（`docs/design/theme/omicsflow_plate.json` 同一份配置，Python/R 双端加载），16S/代谢组/RNA-seq/MultiOmics-GL/scrna/spatial/neoantigen 图件按主题重生成，图注模板四行（标题/方法/如何阅读/数据文件）。
- **报告 v2 / 交付浏览器**：封面（项目、模块核对清单、页数与图数）、目录、每模块核对条+图版+方法+解读留白、方法学附录、中英切换、A4 打印；`00.ReadMe.html` / `result_tree.html` 离线交付浏览器（目录树+图集+表格预览，双击即可打开）。
- **客户演练与商业文档**：16S / bulk RNA-seq / single-cell 三客户场景从收到文件到交付包+一页纸+报价全流程计时（`docs/CLIENT_SCENARIOS.md`、`docs/CLIENT_PLAYBOOK.md`）；报价模型 `docs/PRICING_MODEL.md`；一页纸与免责声明更新。
- **跨产品契约**：`claims_pack` 字段修复（`group`、text count、显示精度）；六模态（amplicon/metabolomics/rnaseq/omt/scrna/spatial）crosscheck 267/267 VERIFIED、0 REFUTED；`figures_manifest.json` 增加 `file_png`/`file_pdf` 别名；Provenio 适配器契约测试 13 passed / 1 skipped。
- **工程化与审计**：干净克隆演练、备份恢复演练（tar.gz→逐文件 sha256 0 mismatch、MD5 0 bad）、`scripts/full_check.sh`、`scripts/stress_web.py`；pip-audit（base 54 依赖 0 漏洞；sc 165 依赖仅 pillow 76 条 advisory 已记录缓解与升级路径）；npm audit（Vite/esbuild dev-only 遗留）；`ARCHITECTURE.md`/`OPERATIONS.md`/`CONTRIBUTING.md`/`docs/TESTING.md`/`docs/ENTITY_IDS.md`/`docs/AUDIT_REPORT.md`。
- **E-Borrow 借用优先硬指标**：`scripts/borrow_check.py` 接入 `make check`（profile full）；`docs/BORROW_LEDGER.csv` 123 调研 / 123 深评 / 49 冒烟日志 / 53 采用 / 28 承重 / 7 底座 / 2 Skill-MCP；自写 L0–L2 逐项 `docs/OWN_CODE_JUSTIFICATION.md`（每项 ≥5 候选）；S4 以 `scipy.stats.false_discovery_control` 替换代谢组自写 BH FDR（行为不变，删除 11 行）；`docs/ARCHITECTURE_BORROW_AUDIT.md`、`docs/FUSION_ARCHITECTURE.md`、`docs/BORROW_RETRO.md`、`docs/PATCHES.md`。
- **验收**：gate 10 数据集通过（含 2 项既有预登记偏差，阈值未放宽）；单元/集成/scrna pytest 通过；六模态 crosscheck 0 REFUTED；Provenio 契约测试通过。

### 公开数据集一键通关验收与交付（2026-12-16，T3）

- `omicsflow gate`：按运行前提交的预登记表 `datasets/gate_registry.json` 在 4 个公开数据集（`rnaseq_o19`、
  交付包→中英报告自动方法学→agent-crosscheck 0.2.0 数值核对→独立 R 参考实现对照→两次子进程运行复现→
  耗时/峰值内存预算；逐数据集输出 PASS/FAIL、根因与 PARTIAL 明细；本次实测 4/4 PASS、0 REFUTED
  （`gate_report.md/json`、`docs/GATE_REPORT.md/json`、`docs/GATE.md`）。
- 预登记表在首次运行前单独提交（`3c4e273`），运行后未修改标准；airway 与公开代谢组 MetaboLights 条目
  标为“待批准下载”，不下载、不计入通过率。
- `docs/CLIENT_DRILL.md` 与 `scripts/gate/client_drill.py`：公开代谢组从合同模板→接收清单→校验→gate→
  交付包与方法学→数据销毁记录的完整演练（实测 7.94 秒，有产物与耗时记录）。
- `benchmark_pack/`：4 个公开任务，含可复制中文提示词、输入、参考输出/图/指标（单文件 ≤2 MB）；
- 测试：新增 `tests/test_gate.py`（6 个）；`tests/test_claims_pack.py` 兼容 crosscheck 0.2.0 新结构化字段；
  修正交付可复现细节（MaAsLin2 日志排除、RNA 交付剥离计时与绝对路径、MultiOmics-GL 缺失 sym 行剔除与警告）。

### 新增（此前功能）

### 波次 6：验证与收尾（2026-12-16）

- 黄金回归测试库（OP 6.1）：`scripts/make_golden.py` 生成 4 套合成夹具（转录组差异、基因集富集、16S 扩增子、代谢组），
  输入与 `expected.json` 存入 `tests/fixtures/golden/`；`tests/test_golden.py` 每次运行重新计算并比对；
  `.github/workflows/ci.yml` 增加显式 Golden step；文档 `docs/GOLDEN_TESTS.md`。
- 输入解析错误注入与模糊测试（OP 6.2）：`tests/test_fuzz.py`（畸形载荷 + 固定种子变异，全部仅抛 `OmicsFlowError`）；
  修复解析器异常未包装、重复表头被 pandas 静默改名、负数/NaN/inf/文本数字、畸形 contrasts YAML、
  非法费率 JSON、空 GMT、样本/分组空值；文档 `docs/FUZZ_TESTING.md`。
- 独立统计审查材料（OP 6.3）：`docs/STATISTICAL_REVIEW.md`（≤1 万字，仅合成设计与预登记数字；待外部审阅）。
- 性能与内存预算（OP 6.4）：`docs/PERFORMANCE_BUDGET.md`（实测汇总、预算余量、未测项；不估算）。
- 文档与包装（OP 6.5）：README/README.zh-CN 补 `amplicon` / `metabolomics` / `report --lang` / `templates` / `quote` /
  `offline-check`、商业级文档索引、CI 与演示数据许可警示；完成干净克隆验收。
- 商业许可审计（OP 6.6）：`docs/LICENCE_AUDIT.md` 逐项列出 55 个 Python 发行包、9 个 R 包、基因集/数据/容器镜像的
  商用/再分发/租用出售结论与替代方案；`docs/THIRD_PARTY.md` 补登 pydantic、numpy、scipy、pandas。
- 商业化边界说明（OP 6.7）：`docs/COMMERCIAL_BOUNDARY.md`（MIT 核心与收费服务界线、客户数据归属、责任限制建议；
  法律条款待作者/法务确认）。

- `omicsflow consistency`：PyDESeq2、R DESeq2、R edgeR 在同一计数矩阵与对比上的引擎一致性对照
  （`common_frac`、log2FC Spearman/Pearson、padj Spearman、显著基因 Jaccard/overlap、方向一致），阈值预登记在
  `docs/CONSISTENCY_RULES.md`；不满足任一项退出码 3（不放行）。R 包只作为本机独立工具经 `Rscript` 调用。
- `docs/BENCHMARK_CONSISTENCY.md`：演示数据（1,000 基因）与规模数据（52,636 基因）的实测数字与差异来源（均未达预登记阈值）。
- 富集扩展（OP 2.4）：登记表 `omicsflow/datasets/genesets_registry.json` 收录 MSigDB Hallmark 与 GO（C5 CC/MF/BP，
  mouse + human，2023.2 / 2022.1）；`omicsflow genesets list|show|fetch`；`omicsflow enrichment --gene-set hallmark|go:cc|go:mf|go:bp`
  与 `project.yaml` 的 `enrichment.gene_set`；版本/许可/sha256 写入 `enrichment.json`、`run_manifest.json` 与报告第 4 节。
  KEGG 因许可限制不内置、不自动下载，只支持本地 `--gmt` 接入。详见 `docs/GENESETS.md`。
- 已知真值验证（OP 2.5）：预登记规则 `docs/KNOWN_TRUTH_RULES.md`，脚本 `scripts/benchmark_known_truth.py`
  （固定种子负二项模拟：混合 8,000 基因/12 样本 + 纯 null 对照），实测 PASS 并生成 `docs/BENCHMARK_KNOWN_TRUTH.md` / `.json`：
  strong 召回 1.000、moderate 0.893、null FPR 0.0065、FDP 0.0728、方向 1.000、纯 null 显著 0 个。

- 16S 扩增子下游（OP 3.2–3.4）：`omicsflow amplicon --table --observations --out`——过滤、CLR、α 多样性
  （Observed/Shannon/Simpson）、β 距离（Bray-Curtis/Jaccard/Aitchison）、PERMANOVA 与 PERMDISP、四方法差异丰度共识
  （ANCOM-BC2 / MaAsLin2 / LinDA / ALDEx2，经 `scripts/amplicon/run_da_methods.R` 本机 `Rscript` 调用，不并入代码）、
  低生物量与污染警示（`W_NO_NEGATIVE_CONTROL` / `W_LOW_BIOMASS` / `W_CONTAMINATION_SUSPECTED`）；
  规则与文案预登记在 `docs/AMPLICON_RULES.md`。已知真值基准 `scripts/benchmark_amplicon.py` 实测 PASS
  （`docs/BENCHMARK_AMPLICON.md` / `.json`：召回 1.000、FPR 0.05、方向 1.000、纯 null 0 个；PERMANOVA p=0.001）。
  上游 3.1（ampliseq/DADA2 容器）待作者批准；3.2 与作者论文数字回归未验证（无公开数字）；3.4 警示文案待作者审阅。

- 代谢组分析（OP 4.1–4.3）：`omicsflow metabolomics --table --observations --out`——定量表接入与缺失过滤、
  KNN(样本近邻 k=5)/中位数插补、PQN+log2、QC CV 与进样顺序 Spearman 漂移、线性模型家族（OLS + 家族内 BH）、
  比值家族（`--ratios`）、防泄漏 PLS-DA（外层 5 折×3 次，训练折内标准化/top-k/内层选成分）、超几何通路富集（`--pathways`）
  与 PCA/火山/QC CV/通路图（图数据 TSV 可核对）；规则预登记在 `docs/METABOLOMICS_RULES.md`。
  已知真值基准与公开工具对照 `scripts/benchmark_metabolomics.py` 实测 PASS（`docs/BENCHMARK_METABOLOMICS.md` / `.json`：
  线性召回 1.000 / FPR 0.000 / 方向 1.000；比值召回 1.000 / FPR 0.200；PLS-DA 混合 CV 1.000、纯 null 0.506；
  与 R `lm` p 最大差 4.98e-14、KNN RMSE 0.3744 vs R `impute.knn` 0.3105、PQN 因子相对差 4.95e-7）。
  与作者论文“207 项中 72 项”回归未验证（无公开数字，由 Claude 本机执行）。

- 客户交付与商务（OP 5.1–5.5）：报告支持 `--lang zh|en|both`（新增 `report_en.html.j2`），自动生成方法学段落
  （含软件版本）、仅证据支持的结论摘要与免责声明；`omicsflow templates` 写出数据接收清单、范围声明、交付清单
  （可对真实交付包算 sha256）、变更与重跑记录、数据销毁记录 5 份模板（`docs/templates/`）；`omicsflow quote`
  按样本数/分析类型/复杂度估算工时与报价（费率可调、附假设）；`omicsflow offline-check` 在拦截 Python socket 的
  子进程里跑完整 demo 实测 PASS（`docs/OFFLINE_CHECK.md`、`docs/offline_check.json`，仅 Python 层、非系统防火墙）；
  `docs/DISCLAIMER.md` 列明已验证范围与未验证项。5.1 作者逐页审、5.5 作者确认未完成，TODO 标 `[~]`。

## [0.2.0] - 2026-12-16

阶段 OP · 波次 1（工程底座）。旧的 `omsflow` 拼写命令已不再提供，统一为 `omicsflow`。

### 新增

- `omicsflow project init/validate/run/status`：标准项目目录（`project.yaml`、`inputs/`、`work/`、`results/`、`run_manifest.json`）。
  `project.yaml` 是唯一参数入口；`run_manifest.json` 记录版本、参数、输入与输出每个文件的 sha256、各阶段耗时与环境快照。
  可复现模式下同一输入重跑，`work/` 与 `results/` 逐字节一致（机器路径、墙钟时间被规范化）。
- `omicsflow validate --dir`：26 种输入错误的校验层，一次列出全部错误/警告/建议，错误码形如 `E_COUNTS_MISSING`；
  `project run` 先校验，有错误即拒绝运行并列出全部问题，警告写入清单。
- 断点续跑：每阶段成功后在 `.stages/<stage>.json` 写检查点（参数与上游输入指纹 + 输出哈希）；
  `project run --resume` 跳过指纹和输出都未变的阶段，上游参数/文件/版本变化时自动重跑该阶段及其下游。
- 结构化日志 `logs/run.jsonl`：`run_start/stage_start/stage_skip/stage_done/run_done/run_failed` 等事件，每行带 UTC 时间戳。
- 错误分级（`omicsflow/errors.py`）：`OmicsFlowError` 带 `code`、`severity`、`hint`、`exit_code`；CLI 退出码
  0 成功、2 用法错、3 需人工（输入/引擎/交付）、4 可恢复（中断/对照工具/演示）、5 致命（内部错误）；
  默认只打印一行分级错误与建议，`--debug` 打印完整堆栈。
- `omicsflow env`（不依赖额外包的运行环境快照 JSON）、`omicsflow version [--json]`。
- `omicsflow serve --project <目录>`：可选只读本地 HTTP 接口，仅允许绑定 127.0.0.1；
  `GET /health /version /validate /status /manifest`，其他方法 405。
- 环境锁：`requirements.lock`（uv 生成，带 sha256 哈希）、`renv.lock`（renv，R 4.6.1）与 `scripts/bootstrap.sh`
  一条命令从干净克隆还原 `.venv` 与 `.Rlibrary`；`docs/ENVIRONMENT.md` 记录验收机快照。
- 本文件 `CHANGELOG.md`、发布流程 `docs/RELEASE.md` 与检查脚本 `scripts/release_check.py`。

### 变更

- 直接依赖里显式声明 `pydantic==2.14.4`（此前只经 gseapy 间接装入）。
- `dataset` 演示仍为 `omicsflow demo --out deliverables/demo`；默认计数使用演示数据，不读取任何课题或客户真实数据。

## [0.1.0] - 2026-12-13

首个可运行版本：`init → prepare → differential（PyDESeq2）→ enrichment（gseapy）→ deliver → report`
一条命令出中文单文件报告与编号交付目录；含 `claims_pack`、`crosscheck` 对照产物与演示数据集（SRP254919 前 1000 高覆盖基因）。