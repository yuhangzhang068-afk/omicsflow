# 架构借用审计（S0 · E-Borrow）

> 日期：2026-12-18 · 范围：OmicsFlow 仓库生产代码（`omicsflow/`、`web/src/`、`scripts/`）与测试；规则：`_briefs/02_BORROW_FIRST_HARD_RULES.md` §3。
> 口径：非空非注释行（Python/TS/CSS/R/SH/JS）；依赖清单以 `pyproject.toml`、`requirements-sc.lock`、`web/package.json` 与 `THIRD_PARTY_LICENSES.md` 为准。

## 1. 自写 / 借用总览

| 层 | 自写代码块 | 自写非空行 | 借用底座 / 关键依赖 | 借用性质 |
|---|---|---:|---|---|
| L0 运行与框架 | Web 薄封装（`omicsflow/web/`）、前端源码（`web/src/`） | 923 + 1,720 = 2,643 | FastAPI + Uvicorn + Pydantic；Vite + TypeScript；stdlib argparse/unittest；Playwright（E2E） | Web 框架/服务器/构建/测试全部借用；自写仅为业务路由与 L3 界面 |
| L1 领域基础设施 | 配置/输入/校验/项目模型（`cli/project/inputs/validation/runlog/environment/security/genesets/datasets`） | 2,606 | pandas / NumPy / PyYAML / Jinja2 / Pydantic / Pillow / python-multipart / remotezip / matplotlib / seaborn / Plotly.js / 自托管字体 | 数据表、模板、图像、上传、前端图、字体借用；自写校验与项目规则为业务 |
| L2 领域引擎 | bulk RNA-seq 适配 `engine_pydeseq2/enrichment/qc/consistency` | 1,096 | **PyDESeq2**、**GSEApy**、formulaic、SciPy | 统计引擎全部外部；自写为 I/O 适配、阈值编排 |
| L2 领域引擎 | 16S + 代谢组 `amplicon/metabolomics` | 1,523 | **vegan / ALDEx2 / ANCOMBC / MaAsLin2 / phyloseq**（R 独立进程）、**scikit-learn**、SciPy | 差异丰度/参考/PLS 借用；自写 PERMANOVA/PCoA/KNN/PQN 等胶水与统计补位（见 JUSTIFICATION） |
| L2 领域引擎 | 单细胞 `omicsflow/scrna/` | 3,918 | **scanpy + AnnData**、squidpy、scrublet、Harmony、leidenalg/igraph、scikit-learn、PyDESeq2、GSEApy；R 参考 scran/scater/SingleR/scDblFinder/splatter | 引擎主干全借用；自写 marker 面板评分/比例检验/交付适配 |
| L2 领域引擎 | 空间 `omicsflow/spatial/` | 2,159 | **squidpy + scanpy**、BayesSpace 参考、SpatialExperiment、spatialLIBD | 空间邻域/统计/SVG 借用；自写管线编排、图件与交付 |
| L3 产品层 | 交付/报告/图版/核对/商业（`gate/plots/t5figures/theme/report/deliver/claims_pack/crosscheck/...`） | 6,968 | Jinja2、matplotlib/seaborn、Plotly.js、**agent-crosscheck（外部 CLI）** | 模板/图库/核对器借用；版式、编号目录、核对条、商业规则为 L3 自写 |
| L3 产品层 | 验证/基准/运维脚本 `scripts/`（含 R 基准与主题配置） | 5,014 | 上述 R/Python/Node 依赖 + 原创 `omicsflow_plate` R/Python 同源配置 | 脚本为业务编排与验收证据 |
| 测试 | `tests/` | 5,573 | stdlib unittest、pytest、Playwright、agent-crosscheck | 测试框架借用 |
| 合计 | — | **31,500**（生产 25,927 + 测试 5,573） | 采用 53 项（见 `docs/BORROW_LEDGER.csv`） | — |

- 关键结论：**L0–L2 算法/基础设施均为借用件支撑**；自写主要集中在 L3（产品层）与 L2 的薄适配/预登记统计补位；没有自写 Web 框架、任务队列、表格/绘图库、DE/单细胞/空间引擎、回归/富集算法。
- 依赖审计证据：`docs/AUDIT_REPORT.md`（base 54 依赖 0 漏洞；sc 165 依赖仅 pillow 76 条 advisory 并记录缓解；npm audit 记录 Vite dev-only 遗留）；`THIRD_PARTY_LICENSES.md`（逐项许可/可商用/仅调用）。
- 台账与冒烟：`docs/BORROW_LEDGER.csv`（123 条、123 条深评、49 条真实冒烟日志于 `logs/borrow/`）；`scripts/borrow_check.py --profile full`。

## 2. 自写 L0–L2 模块清单（按替换优先级）

| 优先级 | 模块（路径） | 层 | 自写行（约） | 自写内容 | 对应借用候选（详见 OWN_CODE_JUSTIFICATION） | 处置 |
|---|---|---|---|---:|---|---|
| P0 | `omicsflow/web/app.py`（队列/SSE 段） | L1 | 180 | FastAPI 路由 + 进程内 ThreadPoolExecutor 队列、SSE 日志、取消 | Huey / RQ / Celery / Dramatiq / Arq（均需 broker） | 保留薄队列（单用户 loopback），列 JUSTIFICATION；多用户再迁 |
| P0 | `omicsflow/amplicon.py` | L2 | 755 | 过滤、CLR、Shannon/Simpson、Bray/Jaccard/Aitchison、PCoA、PERMANOVA、PERMDISP、警戒启发式 | scikit-bio / vegan（R 已作参考）/ QIIME2 / phyloseq / SciPy+statsmodels | 保留；S4 下一替换候选 = scikit-bio（会改 gate 当量，另开提交） |
| P0 | `omicsflow/metabolomics.py` | L2 | 952 | KNN/median 插补、PQN、漂移校正、OLS 线性模型、PLS-DA CV（sklearn 执行）、通路超几何 | scikit-learn（已承重）/ SciPy（已承重）/ ropls / mixOmics / MetaboAnalystR / statsmodels | **S4 已替换 BH → `scipy.stats.false_discovery_control`**；其余保留并核对 |
| P1 | `omicsflow/validation.py` + `inputs.py` | L1 | 850 | 样本表/计数表交叉校验、设计公式、重复列、错误 code/hint | pandera / frictionless / great_expectations / csvkit / Pydantic（已用） | 保留业务校验；Pydantic 负责 schema |
| P1 | `omicsflow/project.py` + `runlog.py` | L1 | 900 | project.yaml 模型、运行记录、日志、环境锁 | DVC / MLflow / ro-crate-py / prov / OpenLineage / sqlite-utils | 保留确定性 JSON + MD5；RO-Crate/PROV 导出列路线图 |
| P1 | `omicsflow/scrna/`（annotation/composition/trajectory 自写段） | L2 | 600 | marker 面板评分、beta-binomial 比例检验、DPT 适配、图件/交付 | scvi-tools / celltypist / decoupler / pertpy / scCODA / muon / SingleR / scran | 核心引擎 scanpy 等已借用；自写段保留并核对 |
| P1 | `omicsflow/spatial/` | L2 | 2,159 | 管线编排、空间图、交付、门禁包装 | squidpy+scanpy（已承重）/ BayesSpace / cell2location / SpatialDE / SPARK-X / stLearn / LIANA | 引擎已借用；自写为编排/图件 |
| P2 | `omicsflow/engine_pydeseq2.py` / `enrichment.py` / `qc.py` / `consistency.py` | L2 | 1,096 | PyDESeq2/GSEApy 适配与阈值规则 | PyDESeq2 / DESeq2 / edgeR / limma / GSEApy / fgsea / clusterProfiler / formulaic | 已全借用；保留薄适配 |
| L3 | `cli.py`、`report.py`、`deliver.py`、`plots.py`、`t5figures.py`、`theme.py`、`claims_pack.py`、`crosscheck.py`、`gate.py`、`entity_ids.py`、`commercial.py`、`quote.py` | L3 | ~14k | 业务规则、版式、图版主题、核对条、验收门、商业模型 | stdlib argparse（已借）/ Jinja2 / matplotlib+seaborn / Plotly.js / agent-crosscheck（外部）/ Typer·Click·Quarto·Datasette 等（评估未采用） | 按规则 L3 可自写；`gate.py` 为项目验收测试夹具 |

## 3. 替换路线（S4 之后的增量）

1. **16S 自写统计**：在独立分支用 `scikit-bio` 替 PCoA/PERMANOVA/PERMDISP 适配（保持输出 schema；重跑 dietswap gate 当量与 vegan 参考对照），预计可删 ~250 行。
2. **验证层**：用 `pandera` 承担列类型/范围校验，保留本项目 code/hint 映射层，预计可删 ~150 行。
3. **谱系/归档**：`ro-crate-py` 输出 RO-Crate 元数据作为附加目录（不改编号目录与 MD5 契约）。
4. **Web 队列**：若开放多用户/远程访问，再切换 Huey 或 RQ；当前 loopback 单用户不引入 broker。

## 4. 质量护栏核对

- 同类只选一个：Web=FastAPI；前端=Vite+TS+Plotly.js；任务队列=进程内薄队列（无第二队列）；RNA-seq 引擎=PyDESeq2（DESeq2/edgeR 仅参考）；scRNA=scanpy（scran/SingleR 仅参考）；空间=squidpy（BayesSpace 仅参考）；图表=matplotlib/seaborn + Plotly.js（未引 D3/ECharts/Vega-Lite）。
- GPL/AGPL：harmonypy、leidenalg、igraph、vegan、ALDEx2、scran、SingleR、BayesSpace（MIT）、phyloseq（AGPL）等全部 `usage_mode=call` 或运行时独立调用，未拷源码进 MIT 核心；`THIRD_PARTY_LICENSES.md` 已列。
- 台账未采用项均有原因（许可证/体量/服务依赖/栈不匹配/同类重复），不计承重。
