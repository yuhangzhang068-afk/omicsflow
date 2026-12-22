# 融合架构一页纸（S3 · E-Borrow；V2 Epic J4 借用复核 2026-12-19）

> 日期：2026-12-18（S3）；V2 复核：2026-12-19 · 结论：OmicsFlow 采用“**借用件做底座与引擎 + 自写只做 L3 产品层/薄适配**”的融合架构；同类只选一个，GPL/AGPL/LGPL 只 call 不嵌入；V2 新增借用与可选缓存边界见 §3、§5。

## 1. 底座与分层（唯一选型）

```
┌──────────────────────────── L3 OmicsFlow 产品层（自写，MIT）────────────────────────────┐
│ 向导长卷工作台（原生 TS/CSS，自绘控件） │ 报告 v2 / 交付浏览器 / 图版册 │ gate 验收门 / 核对条 │
│ 编号目录 02…99 │ claims_pack → crosscheck 条 │ 商业模型/报价 │ 客户话术/一页纸                    │
└───────────────┬──────────────────────────┬────────────────────────────┬────────────────────┘
                │ 调用                       │ 调用                         │ 子进程 call
┌───────────────▼──────────── L1 基础设施（借用）──────────────┐  ┌──────▼───── L0 运行时（借用）──────┐
│ Jinja2 模板 │ matplotlib+seaborn（PNG/PDF）│ Plotly.js 交互图   │  │ FastAPI + Uvicorn（Web API/SSE）      │
│ Pydantic 模型 │ pandas/NumPy/SciPy │ PyYAML │ Pillow │ multipart │  │ Vite + TypeScript（前端构建）         │
│ 自托管 OFL 字体（Source Serif 4/IBM Plex/Noto SC）            │  │ argparse(stdlib) / unittest+pytest    │
└───────────────┬──────────────────────────────────────────────┘  │ Playwright-core（E2E/skill_mcp）       │
                │                                                 │ pip-audit（审计/skill_mcp）            │
┌───────────────▼──────────────── L2 领域引擎（借用）──────────────────────────────┐  └───────────────────┘
│ bulk RNA-seq：PyDESeq2（主）+ GSEApy + formulaic  ｜ 参考：DESeq2 / edgeR / fgsea /  │
│               clusterProfiler（R call；离线 GMT）                                   │
│ RNA-seq 下游（V2）：WGCNA（独立 Rscript call）｜通路/TF 活性：gseapy + SciPy（主）    │
│   可选 R 参考：GSVA / decoupleR（.cache/Rlib；缺包回退 base R）｜先验缓存：CollecTRI/ │
│   STRING（.cache，不入库）                                                          │
│ 多组学（V2）：sklearn/SVD/PLS（主）｜可选 mixOmics（R call）｜MOFA2 仅检测未运行       │
│ scRNA：scanpy + AnnData（主）+ scrublet + harmonypy + leidenalg/igraph + sklearn │
│        + PyDESeq2 伪批量 + GSEApy ｜ 参考：scran/scater/SingleR/scDblFinder（R call）│
│ spatial：squidpy + scanpy（主）｜ 参考：BayesSpace + SpatialExperiment（R call）     │
│ 16S/代谢组：R vegan / ALDEx2 / ANCOMBC / MaAsLin2 / phyloseq（call） + sklearn/SciPy │
│ 数字核对：agent-crosscheck（独立 MIT CLI，`python -m crosscheck`，子进程）           │
└──────────────────────────────────────────────────────────────────────────────────┘
```

## 2. 数据流（单命令链）

`客户文件 / 公开数据 / 可选本地先验缓存（GMT、CollecTRI、STRING）` → `project.yaml/Pydantic（schema）` → `validation.py（跨表业务校验，J4）` → `引擎适配层（PyDESeq2 / scanpy / squidpy / R 子进程）` → `delivery（编号目录 + MD5 + 报告/交付浏览器 + 图版主题）` → `claims_pack → agent-crosscheck verify` → `核对条/报告/一页纸/报价`。

- Web 只是 CLI 的薄封装：FastAPI 路由 + 进程内队列/SSE，不复制分析逻辑；CLI 与 Web 输出同一交付包。
- 所有 R 参考/DA 包通过独立 `Rscript` 进程调用；Python 侧不 import，不拷源码（GPL/AGPL/LGPL 合规）。
- V2 本地先验（CollecTRI/STRING）与可选 R 参考包（GSVA/decoupleR/MOFA2）只在 `.cache/` 与本机 `.cache/Rlib`；不提交 git、不随仓库或交付包分发；缺失时对应分析族降级/跳过并写明原因。
- 所有交付数字由 `claims_pack` 抽取并交给外部 `agent-crosscheck` 校验；六模态 267/267 VERIFIED。

## 3. 同类只选一个（质量护栏）

| 能力 | 选定 | 不并行采用 | 说明 |
|---|---|---|---|
| Web 后端 | FastAPI + Uvicorn | Flask/Django | 唯一 Web 框架；Pydantic 同生态 |
| 前端 | 原生 TS + Vite + Plotly.js | React/Radix/Ark、D3/ECharts/Vega-Lite | 控件原创重绘；图表底座唯一 Plotly.js + Python matplotlib |
| 任务队列 | 进程内 ThreadPoolExecutor 薄队列 | Celery/RQ/Huey/Arq/Dramatiq | 单用户 loopback，不引入 broker |
| RNA-seq DE | PyDESeq2 | DESeq2/edgeR/limma 仅参考 | 避免双主引擎 |
| 单细胞 | scanpy 生态 | Seurat/scvi-tools 仅参考/defer | R 参考只做对照 |
| 空间 | squidpy + scanpy | BayesSpace 仅参考；cell2location 未引入 | 去卷积明确未验证 |
| 16S DA | ALDEx2 + ANCOMBC + MaAsLin2（R call） | LEfSe/PICRUSt2/QIIME2 defer | 无 conda/Docker；三法共识 |
| 富集 | GSEApy（主） | fgsea/clusterProfiler 仅 R 数值参考（call） | 离线 GMT；KEGG 不内置不自动下载 |
| RNA-seq 下游共表达 | WGCNA（独立 Rscript call） | 自写共表达/模块算法 | GPL-2/3 只 call；参考脚本用 base R SVD + WGCNA adjacency |
| 通路 / TF 活性 | gseapy ssGSEA + SciPy ULM（主） | GSVA/decoupleR 仅可选 R 参考（.cache/Rlib，call） | 缺包回退 base R；GSVA/decoupleR 不嵌入 |
| 多组学整合 | sklearn/SVD/PLS-DA（主） | mixOmics 仅可选 R 参考；MOFA2 仅装未运行 | mixOmics DIABLO 为可选对照；MOFA2 未进主链 |
| PPI / TF 先验 | STRING / CollecTRI 本地可选缓存 | KEGG/CIBERSORT 默认关闭；不自动下载 | 缓存不入库、不随交付包分发；缺失自动降级 |
| 数字核对 | agent-crosscheck 外部 CLI | statcheck（参考） | 不叠加第二核对底座 |
| 2D 图件 | matplotlib + seaborn + omicsflow_plate | ggplot2/ComplexHeatmap/ClusterGVis 未进主链 | R/Python 共用同一主题 JSON；ComplexHeatmap/ClusterGVis 仅 defer |

## 4. 自写规模与边界

- 自写总非空行 31,500（生产 25,927 + 测试 5,573）；其中 L3 产品层 ~20k（含 `gate.py` 验收夹具与 scripts），L2 统计补位 ~1k、L0–L1 业务胶水 ~3k；**无自写统计/降维/聚类/回归/富集核心引擎**。
- 自写 L0–L2 正当性见 `docs/OWN_CODE_JUSTIFICATION.md`（每模块 ≥5 候选）；S4 已完成 1 项行为不变替换（BH FDR → `scipy.stats.false_discovery_control`，删除 11 行旧实现）；台账/冒烟见 `docs/BORROW_LEDGER.csv`、`logs/borrow/`。
- 数量（2026-12-19 V2 复核后 `borrow_check --profile full` 实测）：调研 139 / 深评 139 / 下载冒烟 60 / 采用 61（base 7 / load_bearing 22 / utility 15 / reference 15 / skill_mcp 2）/ 承重 29 / 底座 7 / Skill-MCP 2；决策 adopt 61 / defer 40 / reject 38。

## 5. 已知风险与未验证假设

1. **GPL/AGPL**：harmonypy、leidenalg、igraph、ALDEx2、vegan、scran、SingleR、phyloseq 等为 call/运行时调用；对外分发二进制/容器前须复核 GPL 义务（`THIRD_PARTY_LICENSES.md` 已记录）。
2. **安全审计遗留**：sc 锁 `pillow 11.3.0` 76 条 advisory（受 `centrosome<12` 约束，已记录暴露面/缓解/升级路径）；npm dev-only Vite/esbuild advisories，生产只托管 dist（升级 Vite 8 为路线图）。
3. **未替换的 L2 自写统计**：16S PCoA/PERMANOVA/PERMDISP（与 vegan 参考锁定）、代谢组预处理（预登记公式）；替换将改变 gate 当量，需独立提交重跑 gate。
4. **工作流编排**：当前为确定性单机顺序执行 + CLI/Web 子进程；Snakemake/Nextflow 仅调研 defer，未接入主流程。
5. **离线/无服务**：不安装 Docker/conda/Redis；依赖本机 R 4.6.1 与 `.venv-sc` 锁环境；干净克隆需按 lock 安装（`scripts/clean_clone_drill.py`）。
6. **V2 本地缓存与许可边界（2026-12-19 复核）**：CollecTRI、STRING、airway/GSE52778 与 GSVA/decoupleR/MOFA2 仅在本机 `.cache/`（或 `.cache/Rlib`），**未入库、不随仓库/交付包分发**；STRING 为 CC BY 4.0（须署名并注明改动），CollecTRI 数据为 research-use（商业使用/再分发前须复核组成资源原始许可），airway 包 LGPL 且 GEO 数据条款未单独声明（仅本机自测/参考，gate 仍 deferred）。商业分发前须按 `docs/THIRD_PARTY.md` 与 `docs/COMMERCIAL_BOUNDARY.md` 复核。
7. **V2 复核发现与待作者确认**：ANCOMBC 实际许可为 Artistic-2.0（原台账误记 BSD-3-Clause，已更正）；mixOmics 的 Bioconductor DESCRIPTION 为 GPL (>= 2) 而 GitHub 仓库 LICENSE 为 AGPL-3.0（按更保守处理，只 call）；Artistic-2.0（GSVA/clusterProfiler/ANCOMBC/lefser）不在 borrow_check 白名单，维护者已人工确认属自由软件许可并保留版权声明；ggClusterNet/iDEP/Hiplot 许可不明确或仅网站条款，拒绝采用；KEGG、CIBERSORT、PICRUSt2 默认关闭、不自动下载，商业/再分发前待作者确认。
