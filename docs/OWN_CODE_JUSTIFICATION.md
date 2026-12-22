# 自写 L0–L2 模块正当性核对（OWN_CODE_JUSTIFICATION）

> 依据 `02_BORROW_FIRST_HARD_RULES.md` §1：L0–L2 自写模块必须已被开源件替换，或逐项写明**检索 ≥5 个候选**及每个不适合的原因（许可证 / 维护 / 功能缺口 / 体量 / 安全）。
> 对应 S0 审计：`docs/ARCHITECTURE_BORROW_AUDIT.md`；全部候选与实时元数据：`docs/BORROW_LEDGER.csv`。
> 原则：本项目的 L3 产品层（界面/版式/业务规则/胶水/预登记验收）允许自写；下列为仍保留的 L0–L2 自写部分，其余统计引擎已替换为 PyDESeq2 / scanpy / squidpy / R 包 / SciPy 等借用件。

## J1. Web 任务队列 + SSE 日志（`omicsflow/web/app.py` 队列段，L1）

**自写内容**：单进程进程内 `ThreadPoolExecutor` 队列、任务字典、子进程取消、SSE 日志转发。FastAPI/Uvicorn/Pydantic 已为 L0/L1 借用底座。

| 候选 | 许可 | 最近更新（2026-12 核对） | 评估 |
|---|---|---|---|
| Huey | MIT | 活跃 | 需 SQLite/Redis 事件队列与 consumer 进程；本地单用户 loopback 只跑一个 uvicorn，引入第二守护进程与状态文件 |
| RQ | BSD-3-Clause | 活跃 | 强依赖 Redis 服务；本机无 Docker/不装服务，离线交付环境不可控 |
| Celery | BSD-3-Clause | 活跃 | broker/worker 体系与 kombu/billiard 传递依赖重；单机单人过度设计 |
| Dramatiq | LGPL-2.1 | 活跃 | 仍需 Redis/RabbitMQ；LGPL 依赖增加分发审查，且无必要 |
| Arq | MIT | 活跃 | Redis + asyncio 重写执行链；与“子进程跑 CLI + 同步取消”模型冲突 |
| （对照）FastAPI BackgroundTasks | MIT（已借） | — | 仅适合轻后台任务，无队列/取消/SSE 语义；自写薄队列约 180 行更小 |

**保留理由**：单用户本地 127.0.0.1、无 broker、离线可用；队列数据只在进程内，重启即清空，不引入外部服务与安全面。**替换路线**：若开放多用户/远程访问，首选 Huey（SQLite 档）或 RQ；接口（提交/取消/SSE）已隔离在 `app.py`。

## J2. 16S 统计补位（`omicsflow/amplicon.py`，L2）

**自写内容**：特征过滤、CLR、Shannon/Simpson、Bray-Curtis/Jaccard/Aitchison、PCoA、PERMANOVA、PERMDISP、阴性对照/低生物量警戒启发式。差异丰度主路径已经是 R 包（ALDEx2/ANCOMBC/MaAsLin2）独立进程调用，参考实现为 vegan。

| 候选 | 许可 | 最近更新 | 评估 |
|---|---|---|---|
| scikit-bio | BSD-3-Clause | 活跃 | **首选替换**：含 `skbio.stats.distance.permanova`/PCoA/距离；但安装会改变 gate 数值与当量，需同步重跑 dietswap（本轮未冒险混入）；列 S4 下一项 |
| vegan（R，已借参考） | GPL-2 | 活跃（2026-08 包日期） | 已用于 `scripts/amplicon/vegan_reference.R` 做独立参考；逐样本循环/R 子进程开销大，不适合 pipeline 内每步调用 |
| QIIME 2 | BSD-3-Clause | 活跃 | 需要独立 conda 环境（q2 插件链），本机按约束不装 conda/Docker；体量大 |
| phyloseq（R） | AGPL-3 | 已安装 | 仅数据容器/导出（已用于 `export_r_datasets.R`，只 call）；不含 PERMANOVA 主算法 |
| SciPy + statsmodels | BSD-3-Clause | 活跃 | SciPy 已借（距离/检验）；`statsmodels` 无 PERMANOVA/PCoA，仍需自写组合 |
| scikit-learn | BSD-3-Clause | 活跃 | 可做 PCA/MDS，但 Bray-Curtis/PERMANOVA 置换检验需另写；不能直接替换 |

**保留理由**：自写部分约 250 行、无新依赖、与预登记规则/vegan 参考逐位对齐（当前 gate 通过）；未达到“必须替换”的阻塞，但已登记替换路线（scikit-bio，独立提交并重跑 gate）。

## J3. 代谢组预处理与统计补位（`omicsflow/metabolomics.py`，L2）

**自写内容**：缺失过滤、KNN/median 插补、QC/漂移校正、PQN、OLS 线性模型、PLS-DA 分层 CV 编排、通路超几何。PLS/标准化/CV 指标由 scikit-learn 执行；**BH FDR 已在 S4 替换为 `scipy.stats.false_discovery_control`**。

| 候选 | 许可 | 最近更新 | 评估 |
|---|---|---|---|
| scikit-learn（已承重） | BSD-3-Clause | 活跃 | 已承担 PLSRegression/StandardScaler/StratifiedKFold/balanced_accuracy；保留为 PLS-DA 核心 |
| SciPy（已承重） | BSD-3-Clause | 活跃 | 已替换 BH FDR（S4）；承担 t 检验/超几何 |
| ropls（R） | CeCILL（copyleft） | 已安装，包日期 2024 | 可做 OPLS-DA 参考，但当前脚本未调用；需 R 子进程与参数映射，留路线图（只 call） |
| mixOmics（R） | GPL | 活跃 | 多组学 PLS/DIABLO，功能超出当前单表预登记规则；GPL 只可 call，体量大 |
| MetaboAnalystR | MIT（仓库） | 活跃 | 需 Java/大量依赖，平台级；与本机轻量 CLI 不匹配 |
| xcms（R） | GPL | 活跃 | 原始 LC-MS 峰提取，不处理定量表；输入层不适用 |
| statsmodels | BSD-3-Clause | 活跃（sc 环境已装） | 可替 OLS，但 base 环境未锁该依赖；迁移会引入额外依赖，留路线图 |

**保留理由**：预处理公式为本项目预登记统计规则（`docs/METABOLOMICS_RULES.md`）的透明实现，约 200 行；核心多变量算法已借 scikit-learn，已验证的 BH 已借 SciPy；ropls/statsmodels 替换列入路线图。

## J4. 输入与项目校验（`omicsflow/validation.py` / `inputs.py`，L1）

**自写内容**：样本表/计数表交叉校验、重复列、设计公式与对照、分级错误 code/hint（中文+英文）；schema 校验已用 Pydantic（`project.py`）。

| 候选 | 许可 | 最近更新 | 评估 |
|---|---|---|---|
| Pydantic（已采用） | MIT | 活跃 | 已负责 project.yaml/API 请求模型；无法表达跨文件（样本表×计数表×设计）规则 |
| pandera | MIT | 活跃 | 列级 schema 强；但自定义 code/hint 与中文行号定位需重包异常；传递依赖较多，本轮拒绝 |
| frictionless | MIT | 活跃 | 数据包描述规范；交叉表/设计矩阵业务规则仍需自定义 checks，体量偏大 |
| great_expectations | Apache-2.0 | 活跃 | 偏数据仓库批处理，依赖重、离线文档成本高；不贴合单机 CLI |
| csvkit | MIT | 活跃 | CLI 表格检查可借思路，无设计矩阵/样本对齐语义 |
| 自写规则层 | — | — | 约 300 行，纯 stdlib+pandas，错误可被 CLI/Web 稳定解析；保留 |

**保留理由**：业务规则与错误契约是 L3 产品逻辑；Pydantic 已承担通用 schema；替换需在不丢 code/hint 前提下映射 pandera，列入路线图。

## J5. 项目/运行/交付元数据存储（`omicsflow/project.py`、`runlog.py`、`deliver.py` 元数据段，L1）

**自写内容**：project.yaml、run.json、environment.json、delivery.json、MD5/SHA-256、编号目录布局；Pydantic 负责模型。

| 候选 | 许可 | 最近更新 | 评估 |
|---|---|---|---|
| Pydantic（已采用） | MIT | 活跃 | 配置与模型校验已借 |
| DVC | Apache-2.0 | 活跃 | 面向大文件版本控制，需初始化/缓存/远端；离线交付包 MD5 已足够，引入增加状态与故障面 |
| MLflow | Apache-2.0 | 活跃 | 需跟踪服务/DB，体量大；本地单机不匹配 |
| ro-crate-py | Apache-2.0 | 活跃 | 可作 RO-Crate 附加导出；当前编号目录+MD5+SHA 契约冻结，未引入（路线图） |
| prov（W3C PROV） | MIT | 稳定 | 谱系模型参考；当前 lineage 为 run.json/delivery.json，PROV 导出可作未来附加，不替换主存储 |
| OpenLineage | Apache-2.0 | 活跃 | 事件标准需 collector；无服务端不适用 |
| sqlite-utils/Datasette | Apache-2.0 | 活跃 | 只读浏览替代需服务/额外生成步骤；交付浏览器已静态离线实现 |

**保留理由**：确定性 JSON + 相对路径 + 校验和是交付契约与 Provenio 契约测试的基础，约 300 行业务胶水；已借 Pydantic 做校验，RO-Crate/PROV 作为未来附加输出。

## J6. 数字核对声明抽取与适配（`claims_pack.py`、`crosscheck.py`、`scrna/crosscheck.py`，L2/L3 边界）

**自写内容**：从交付表/报告抽取声明（claim）、schema 归一化、调用外部核对器并汇总。**核对器本身已借用独立 MIT 工具 `agent-crosscheck`（子进程 `python -m crosscheck`，不 import、不拷源码）**；S4 未改该替换。

| 候选 | 许可 | 最近更新 | 评估 |
|---|---|---|---|
| agent-crosscheck（已采用） | MIT | 本地/活跃 | 已承担 verify；本项目自写仅声明抽取/字段映射（无法由通用核对器替代，因字段 schema 是 OmicsFlow 交付契约） |
| statcheck（R） | GPL-3 | 稳定 | 面向论文 p 值/统计量一致性，不能核对本产品表格数值与图注；GPL 只可 call |
| Great Expectations | Apache-2.0 | 活跃 | 数据期望校验，不输出 claim/verify 结构化核对条 |
| pandera | MIT | 活跃 | schema 约束强，无“数字与句子一致”逆向核对 |
| frictionless | MIT | 活跃 | 数据包校验，无 claim 抽取 |
| （对照）自写数字表 | — | — | 约 250 行，按 `crosscheck.claims/0.1` 输出；字段修复已使六模态 267/267 VERIFIED |

**保留理由**：声明抽取与字段映射是产品契约层；真正的核对算法由 agent-crosscheck 承担。保留薄适配并记录字段修复（`docs/CROSSCHECK_FIELD_RESPONSE.md`）。

## J7. 单细胞自写段（`omicsflow/scrna/annotation.py`、`composition.py`、`trajectory.py`、图件/交付，L2）

**已借核心**：scanpy/AnnData（QC/HVG/PCA/邻居图/UMAP/marker/DE）、scrublet（双细胞）、harmonypy（批次）、leidenalg/igraph（聚类）、scikit-learn、PyDESeq2（伪批量）、GSEApy（富集）；R 参考 scran/scater/SingleR/scDblFinder/spatter（独立进程）。

| 候选 | 许可 | 最近更新 | 评估 |
|---|---|---|---|
| scvi-tools | BSD-3-Clause | 活跃 | 深度整合/去卷积需 PyTorch，体量大、本机与 gate 时间预算不匹配；defer |
| celltypist | MIT | 活跃 | 自动注释需下载模型权重；离线契约/预登记 marker 面板不匹配；defer |
| decoupler | BSD-3-Clause | 活跃 | 通路活性不属于预登记 gate 指标；不引入 |
| pertpy | BSD-3-Clause | 活跃 | 扰动实验分析，不适用于当前数据设计 |
| scCODA | BSD-3-Clause | 活跃 | 贝叶斯比例模型需 PyTorch/TensorFlow，体量大；当前 beta-binomial 自写已通过预登记（比例项） |
| muon | BSD-3-Clause | 活跃 | 多组学容器，当前单模态不适用 |
| SingleR / scran / scater（已借参考） | GPL-3 | 活跃 | 已作为独立 R 参考；不作为 Python 主引擎 |

**保留理由**：自写段仅 marker 面板评分、beta-binomial 比例检验与编排/图件；所有大规模统计/降维/聚类由借用件执行。替换候选均因体量/离线/预登记或适用性不匹配暂不采用，留路线图（celltypist/scCODA）。

## J8. 空间转录组自写段（`omicsflow/spatial/`，L2）

**已借核心**：squidpy + scanpy（邻域图/SVG/空间自相关/配体受体探索性）、PyDESeq2/Python 统计；R 参考 BayesSpace、SpatialExperiment、spatialLIBD（独立进程）。自写为管线编排、空间图件、交付与 gate 包装。

| 候选 | 许可 | 最近更新 | 评估 |
|---|---|---|---|
| squidpy（已承重） | BSD-3-Clause | 活跃 | 已承担空间邻域/统计；主引擎 |
| scanpy（已承重） | BSD-3-Clause | 活跃 | 表达预处理/聚类/UMAP 已借 |
| BayesSpace（已借参考） | MIT | 活跃 | 已作 R 参考（vs BayesSpace ARI 0.3262）；不嵌 Python 主流程 |
| cell2location | Apache-2.0（以仓库为准） | 活跃 | 去卷积需 GPU/大模型，本轮明确未验证；不引入 |
| SpatialDE / SPARK-X | BSD/Artistic 系（需核） | 活跃 | 空间可变基因方法；当前 SVG 由 squidpy 覆盖，避免第二套 |
| stLearn / LIANA | MIT/BSD 系（需核） | 活跃 | 配体受体/细胞互作；当前固定 not_run（确定性/离线），不引入 |
| （对照）自写编排 | — | — | 约 600 行非算法业务胶水，保留 |

**保留理由**：算法均在 squidpy/scanpy/R 参考中；自写为编排与交付。其余候选因依赖体量/未预登记/去卷积未验证而 defer。

## J9. bulk RNA-seq 薄适配（`engine_pydeseq2.py`、`enrichment.py`、`qc.py`、`consistency.py`，L2）

**已借核心**：PyDESeq2（DESeq2 风格 NB-GLM）、GSEApy（富集）、formulaic（设计矩阵）、SciPy（统计）；R 参考 DESeq2/edgeR（独立进程）。

| 候选 | 许可 | 最近更新 | 评估 |
|---|---|---|---|
| PyDESeq2（已承重） | MIT | 活跃 | 主 DE 引擎；base 锁审计 0 漏洞 |
| DESeq2（R） | LGPL-3 | 活跃 | 已作一致性参考；不替换 Python 主引擎（双引擎避免） |
| edgeR（R） | GPL-2+ | 活跃 | 已作显著集合参考（rnaseq_o19 偏差记录）；只 call |
| limma（R） | GPL-2+ | 活跃 | 已安装未调用；路线图 limma-voom 参考 |
| GSEApy（已承重） | BSD-3-Clause | 活跃 | 主富集引擎；离线 GMT |
| fgsea / clusterProfiler（R） | MIT / Artistic-2.0 | 活跃 | 已安装未调用；defer 为 R 参考 |
| formulaic（已承重） | MIT | 活跃 | 设计公式解析已借 |

**保留理由**：自写 `engine_pydeseq2.py` 等为 ~1,096 行 I/O 适配、QC 阈值与报告，不含回归/富集算法；全部可替换点已借。

## J10. CLI 解析（`omicsflow/cli.py`，L0/L3 边界）

**实际情况**：使用 Python 标准库 `argparse`（借用标准库，非自写框架）；自写仅是 25+ 子命令的注册与参数胶水。

| 候选 | 许可 | 最近更新 | 评估 |
|---|---|---|---|
| argparse（stdlib，已借） | PSF | 随 Python | 无额外依赖；现有 25+ 子命令/错误输出/gate 解析已稳定 |
| Typer | MIT | 活跃 | 需重写全部子命令签名与帮助输出，破坏 CLI 契约/测试；收益低 |
| Click | BSD-3-Clause | 活跃 | 同上；需引入新装饰器风格 |
| Rich | MIT | 活跃 | 终端美化，不改变功能；CLI 输出被测试/脚本解析，富文本转义/宽度不稳 |
| Python-Fire | Apache-2.0 | 维护弱 | 隐式类型/帮助输出不稳定，不适合正式 CLI 契约 |
| Clize | MIT | 维护弱 | 生态小、帮助格式变化，迁入无收益 |

**保留理由**：argparse 为借用标准库；自写为 L3 胶水。Typer/Click 迁移列入未来大版本（需同步改文档/测试/gate），本轮拒绝。

## J11. 报告/交付/图版版式（`report.py`、`deliver.py`、`plots.py`、`t5figures.py`、`theme.py` 等，L3）

- 借用底座：Jinja2（模板）、matplotlib/seaborn（PNG/PDF 图版）、Plotly.js（交互图）、agent-crosscheck（核对条数字）、自托管 OFL 字体。
- 自写部分：编号目录 02…99、核对条、报告 v2 版式、`omicsflow_plate` 主题配置与“如何阅读”图注、交付浏览器离线交互——按 `01_UI_DOCTRINE_V2.md` 属 L3 产品层（界面与个性化），**允许自写**。
- 已评估未采用的替代：Quarto（需外部 TeX/Chromium，A4 由 CSS print 已达标）、Jupyter Book（偏 notebook）、Datasette（需服务）、Vitessce（需 React 运行时）、D3/ECharts（与 Plotly.js 竞争，同类只选一）、MultiQC（GPL call，无法承载核对条/图版版式）。均写入台账。

## J12. 验收门 `gate.py`（L3 测试夹具）

- 使用 stdlib unittest/CN 运行与外部 R/Python 参考；`gate.py` 是**项目验收用例/夹具**（预登记阈值、10 数据集、偏差记录），不是领域算法库；按规则归 L3/测试基础设施。
- 候选：pytest/unittest（已借）、agent-crosscheck（已借核对）、pandera/Great Expectations（schema/期望校验，无法表达预登记 gate 四关/偏差规则）、statcheck（不适用）。保留自定义验收门以冻结预登记标准（不可放宽）。

## 结论

- 53 项采用（其中 7 项 base、28 项 load_bearing、2 项 skill/MCP）全部在依赖清单或集成文件中真实出现，并有 49 份冒烟日志（`logs/borrow/`）。
- 仍自写的 L0–L2 模块均在上表逐项列出 ≥5 候选及不适用原因；S4 已完成 1 项行为不变替换（BH FDR → SciPy），后续替换路线写入 `docs/ARCHITECTURE_BORROW_AUDIT.md` §3 与 `docs/FUSION_ARCHITECTURE.md`。
