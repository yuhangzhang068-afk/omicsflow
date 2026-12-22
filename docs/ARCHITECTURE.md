# OmicsFlow 架构（0.3 基线）

OmicsFlow 是本地优先的组学下游分析与交付工具：输入计数矩阵/定量表/10x 矩阵，输出带编号目录、双语报告、图件、数值核对包和运行记录的交付包。设计原则：**不造黑盒**（所有步骤可从命令行复现）、**不隐藏偏差**（阈值预登记、门禁报告如实记录）、**数据不出本机**（无云服务、Web 仅绑定 127.0.0.1）。

## 1. 系统分层

```
输入层        omicsflow/inputs.py, validation.py, security.py, environment.py
              counts/table/10x/Visium/h5ad → 编码错误/警告（E_*/W_*），一次报全
项目层        omicsflow/project.py（project.yaml → validate/run/status/resume/checkpoints）
              ├─ 预处理   prepare + QC (qc.py) + 样本级指标
              ├─ 差异引擎 engine_pydeseq2.py（DESeq2 Wald + BH） / 一致性 consistency.py
              ├─ 富集     enrichment.py + genesets.py（MSigDB Hallmark / GO，本地 GMT）
              └─ 打包     deliver.py + report.py + templates/report*.html.j2
模态引擎      amplicon.py（16S，R 参考 vegan/ALDEx2/ANCOMBC 等）
              metabolomics.py（代谢组差异/ROC/OPLS-DA 等）
              scrna/（IO→QC→预处理/Harmony→聚类/注释→marker→DE→enrichment→组成→轨迹→图件→报告→delivery）
              spatial/（Visium 读取→QC→归一化→空间域/标记→SVG→配体-受体→图件→报告→delivery）
质量与门禁    gate.py（预登记数据集 × 四关：参考实现/已知真值/crosscheck/性能内存；复现运行）
              claims_pack.py + crosscheck.py + scrna/crosscheck.py + spatial/crosscheck_pack.py
交付与浏览    delivery.py / scrna/delivery.py / spatial/delivery.py → 编号目录 + README + MD5 + 兼容别名
              report.py / scrna/report.py / spatial/report.py（中英双语、单文件 HTML）
              web/（FastAPI 薄封装，子进程调用 CLI，SSE 日志，上传/检测/运行/结果/对照）
商业化        commercial.py / quote.py（费率与工时） + templates/（询价/范围/变更/销毁）
              docs/CLIENT_PLAYBOOK.md、docs/CLIENT_ONE_PAGER.md、docs/DISCLAIMER.md
```

**调用方向**：Web 只通过 `subprocess` 调 CLI/分析函数；CLI 编排模态引擎；模态引擎共用 `qc/inputs/report/claims_pack`；`gate` 是验收外壳，不参与客户数据路径；`scrna/` 与 `spatial/` 为独立包，不修改旧三模态默认行为。

## 2. 数据流（一次运行）

1. **输入与校验**：`inputs.py` 读取样本表/矩阵，检查重复 ID、样本列不一致、非整数计数、零表达基因等；`validation.py` 汇总 `errors/warnings`，错误带编码与可操作下一步。
2. **项目运行**：`project run` 按 phase `prepare → differential → enrichment → package` 执行，每阶段写 checkpoint（fingerprint + outcome + elapsed）；支持 `--resume` 跳过未变化阶段；`run_manifest.json` 记录每阶段状态/耗时/警告。
3. **交付打包**：写编号目录、`README.md`/`readme.txt`、`delivery.json`、`delivery_manifest.json`；新模态写 `00.ReadMe.html`、`result_tree.html`、`MD5.txt`，保留旧路径别名（`0.SupFile→98.SupFile`, `6.Report→99.Report`）。
4. **报告**：从 `report.build_context` / 各模态上下文渲染单文件 HTML（内嵌 PNG base64），中英双语、含「数据与分析流程」与局限；静态 `report.html` 可离线打开。
5. **数值核对**：`claims_pack` / 模态 crosscheck 包把报告关键数字转成主张（`crosscheck.claims/0.1`），`agent-crosscheck verify` 逐条与数据表/报告文本核对；`crosscheck_run.json` 记录工具 commit、VERIFIED/REFUTED 计数。
6. **门禁**：`gate` 对公开预登记数据集跑双次/独立 R 参考/已知真值/性能内存/复现一致性，合并写 `gate_report.md/json`。
7. **Web**：本地服务保存上传到工作区，检测模态与列，串行执行 CLI 子进程，流式返回日志与结果；不重写分析逻辑。

## 3. 模态与已验证范围

| 模态 | 入口 | 交付骨架 | 最新 gate（2026-12-18） | 已知限制 |
|---|---|---|---|---|
| bulk RNA-seq | `project run` / `differential` / `demon` | 旧 `0.SupFile…6.Report`（部分迁移） | `rnaseq_o19` 通过含 1 偏差（24/24） | edgeR 显著集合不一致 1 项 |
| 16S 扩增子 | `amplicon` / `gate` 注册表 | `gate` 编号目录；独立 CLI 为裸输出 | `amplicon_dietswap` 34/34 | 独立 CLI 无图库/编号目录；PICRUSt2 未实现 |
| 代谢组 | `metabolomics` | 旧骨架 + PDF/PNG | `metabolomics_nutrimouse` 43/43 | OPLS-DA 未集成；Web 未接执行器 |
| 单细胞 | `scrna` | 新 `01…99` 编号目录 | `sc_pbmc3k` 通过含偏差 / `sc_simulated` 通过 / `sc_pbmc_multi` 通过 | marker Jaccard 与 SingleR 逐细胞一致度偏差；CellChat 未做 (`[~]`) |
| 空间转录组 | `spatial` | 新 `01…99` 编号目录 | `sp_dlpfc`/`sp_mouse_brain`/`sp_simulated` 全通过 | 去卷积未验证；配体受体探索性；Visium HD/Slide-seq 不支持 |

旧 3 模态未完全按诺禾编号目录迁移；对照表与逐项目标见 `docs/DELIVERY_LAYOUT.md`、`omicsflow/web/compat.json`。

## 4. 核心契约与文件

| 契约 | 文件/生成端 | 读取方 | 兼容性 |
|---|---|---|---|
| CLI 命令面 | `omicsflow/cli.py`、`omicsflow/scrna/__main__.py`、`spatial_cmd.py` | Web、gate、Provenio 适配器 | 参数保持向后兼容，新增参数可选 |
| 交付包 | `delivery.json`（modality/name/levels/files…） | Provenio `omicsflow_contract.inspect_package`、Web | 新模态带 `compat_aliases`；旧骨架可读 |
| 图件清单 | `figures/figures_manifest.json`（`id,path,file_png,file_pdf,title_*,caption_*,how_to_read_*`） | 报告、Web、Provenio | 保留 `path`/`pdf` 同时提供 `file_png`/`file_pdf` |
| 报告位置 | 新模态根 `report.html` + `99.Report/report.html`；旧 `6.Report/report.html` | Provenio 按根→99.Report→6.Report 查找 | 兼容旧路径 |
| 数值主张 | `crosscheck_pack/claims.json` schema `crosscheck.claims/0.1`；`manifest.json`；`verify_report.json` | agent-crosscheck、Provenio | 字段见 `docs/CROSSCHECK_FIELD_RESPONSE.md` |
| 门禁注册表 | `datasets/gate_registry.json`（10 数据集：kind/input/criteria/预登记阈值） | `omicsflow gate` | 阈值不可运行时放宽；新增需预登记 |
| 模块对照 | `omicsflow/web/compat.json` ↔ `docs/DELIVERY_LAYOUT.md` | Web 对照页 | 有/部分/无 53 项 |
| 跨产品适配 | Provenio `provenio/adapters/omicsflow*.py` 契约测试 | Provenio Studio | 测试见 `docs/PROVENIO_CONTRACT_REPORT.md` |

**统一实体 ID**（跨产品引用规则，详见 `docs/ENTITY_IDS.md`）：项目 `project:<slug>`；数据集 `dataset:<registry-id>`；运行 `run:<project>:<utc-timestamp>:<short-hash>`（`run_manifest.json` / 运行目录）；图 `fig:<dataset-or-package>:<manifest-id>`；主张 `claim:<dataset-or-package>:<Cxxx>`（claims.json 中已有 `C001…`）。

## 5. 安全、隐私与合规

- 默认离线；无遥测、无外部上传、无云模型调用（`docs/OFFLINE_CHECK.md` 记录断网演示）。
- Web 只接受 `127.0.0.1`/`localhost`，非回环地址在 `omicsflow/web/cli.py` 拒绝；上传文件按扩展名与大小校验并限制在 workspace 下。
- 许可证：主项目 MIT；第三方 Python/R 依赖清单见 `THIRD_PARTY_LICENSES.md`；GPL/AGPL 包（harmonypy/leidenalg/igraph、R 若干包）仅运行时调用，不复制源码、不静态链接。
- 不读取客户/课题组真实数据、不读取未发表数据；公开数据下载记录在 `docs/DATASET_PROVENANCE.md`。
- 免责声明：不用于临床诊断/医疗决策，不保证生物学结论；详见 `docs/DISCLAIMER.md`。

## 6. 性能与容量（预算）

- 参考实现/gate 预算：scrna `sc_pbmc3k ≤120s/4GiB`、`sc_pbmc_multi ≤600s`（并发环境偏差见 `ROADMAP_LONGRUN.md`/`REVIEW_LOG.md`）；spatial 各数据集 ≤ 预算；RNA-seq 132s 级；16S 26s 级；驱动测试 `scripts/scale_run.py`、`tests/smoke_sc_spatial.py`。
- 本地磁盘：`.cache/` 为可再生成缓存（上限 15 GiB 约定），不纳入版本控制；`demo_ready/` 仅本机演示包（gitignored）。

## 7. 已知架构限制与路线

- 旧 3 模态统一编号目录迁移与第二档图件（16S：稀释曲线/NMDS/UPGMA/距离热图/ANOSIM/MRPP/LEfSe/随机森林/韦恩/相关性；代谢组 OPLS-DA/相关性；RNA-seq 独立 GO 点图/Network）在 T8 逐项评估，见 `docs/FEATURE_MATRIX.md` 与 `docs/DELIVERY_LAYOUT.md`。
- `12.CellCellCommunication` 未执行（标 `[~]`）；去卷积需要单细胞参考；KEGG 许可、PICRUSt2 独立环境列为路线图。
- 单细胞/空间尚无完整 R 聚类参考对照（仅 PBMC3k 完整；Kang 只做 R DESeq2 伪批量回退）。
- Web 代谢组运行器未接入；16S 独立 CLI 无图库；空间配体-受体在 gate 确定性模式固定 `not_run`。
- `agent-crosscheck figures` 图件字段请求 #3–#10 未完成（见 `docs/CROSSCHECK_FIELD_RESPONSE.md`）。
