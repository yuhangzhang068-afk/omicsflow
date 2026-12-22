# OmicsFlow 客户一页纸

**一句话**：把已给定的组学定量表/计数矩阵，在本地离线跑成可核对、可复现、可交付的客户报告；本机 Web 工作台（127.0.0.1）演示与自助一步直出，数据不出本机。

## 能做什么（10 个公开数据集 10/10 通过 gate；2 个数据集含预登记偏差，阈值未放宽）

| 模态 | 内容 | 公开验收结果 |
|---|---|---|
| 单细胞转录组（scrna） | QC（MAD 自适应）、双细胞、HVG、PCA/UMAP/t-SNE、Leiden 分辨率扫描、Harmony 整合（多样本）、marker、标志打分+SingleR 注释、伪批量 DESeq2 差异、比例、富集、轨迹/细胞通讯（探索性） | `sc_simulated` 通过（24 图，82/82 VERIFIED）；`sc_pbmc3k` 通过含 2 项偏差（21 图，99/99；marker Jaccard 0.2166<0.5、逐细胞注释加权准确率 0.5619<0.85，簇级多数一致 0.9338 仅诊断）；`sc_pbmc_multi`（Kang 2018，29,030 细胞）通过（25 图，198/198；伪批量 7 类细胞、8,922 显著） |
| 空间转录组（spatial，Visium spot 级） | spot QC、空间域聚类、Moran's I SVG、邻域富集/共现、marker 叠加/H&E、配体受体（探索性）、去卷积（有参考才做） | `sp_dlpfc` 通过（20 图，32/32；对人工层 ARI 0.3547，vs R BayesSpace ARI 0.3262，SVG top100 重叠 0.77）；`sp_mouse_brain` 通过（20 图，32/32）；`sp_simulated` 通过（19 图，32/32；ARI 0.9132，SVG recall 0.8269/precision 0.8776） |
| RNA-seq | 质控、PyDESeq2 差异表达（Wald + BH）、Hallmark/GO 基因集富集、火山图/MA/热图 | `rnaseq_o19`：通过，含 1 项偏差（edgeR 显著集合不一致，已如实写入局限） |
| 16S 扩增子 | 多样性、PERMANOVA/PERMDISP、4 个 R 差异丰度方法共识（ALDEx2 方向已修正，共识阳性 70 个） | `amplicon_dietswap`：通过，0 REFUTED |
| 代谢组 | 线性模型（q 值）、PLS-DA、火山图与 QC | `metabolomics_nutrimouse`：通过，0 REFUTED |

每个数据集都自动产出交付包、中英文单文件 HTML 报告（自动“数据与分析流程”一节、数值核对徽章、局限、客户填写区）、文件哈希、数值核对（agent-crosscheck：0 REFUTED）与独立参考实现对照。新模态 scrna/spatial 使用诺禾式编号目录（01.RawData、02.QC…98.SupFile、99.Report、00.ReadMe.html、MD5.txt，每个编号目录中英 README），旧路径保留兼容别名。旧 3 模态的编号目录/第二档模块补缺见 `docs/DELIVERY_LAYOUT.md`（差距如实列出）。

## 本机 Web 工作台

`omicsflow serve --host 127.0.0.1 --port 8791`：左栏项目与历史、中间向导/运行/结果、右栏路径提示；上传自动检测模态、参数向导、预估耗时内存、分步进度与实时日志、图库（Plotly 交互图 + 自包含 HTML）、表格预览、核对徽章、MD5 校验、一键下载 zip、与诺禾模块对照页。数据只写本机工作区，仅绑定 127.0.0.1，不上传云端。前端为 Vite + 原生 TS + Plotly.js，期刊编辑部风（衬线标题、纸底、单一强调色）。

实测（Playwright，Chrome）：PBMC3k 700 细胞子集上传→运行→21 图→数值核对 91/91→zip SHA-256 校验通过；耗时口径两批：T7 快速演示 22.4 s，T8 持久化 e2e 运行 99babc0d 为 77.3 s（同一子集、21 图/91/91/98 文件一致，含完整报告与校验；对外承诺以 77.3 s 为准）；RNA-seq 内置 demo 9.9 s→18 图；16S 内置示例 1.9 s 运行成功但**图库 0 张**（独立 CLI 未出图，不写成有图）。详见 `docs/WEB.md`。

## 需要客户提供什么

1. 单细胞：10x 计数矩阵（mtx 三件套/h5）或 `.h5ad`；可选样本表（sample、group、batch 列）用于伪批量差异与整合。不是 FASTQ，不做 CellRanger/STARsolo 上游。
2. 空间：10x Visium outs 目录或带 `obsm['spatial']` 的 `.h5ad`；去卷积需另提供单细胞参考；Visium HD 与 Slide-seq 不在本轮。
3. RNA-seq / 16S / 代谢组：已定量计数矩阵或特征表 + 样本表（sample、分组列；可带批次/协变量）+ 对照/目标组定义。KEGG 通路暂不做（许可证待核）。
4. 不是 FASTQ：上游质控/比对/定量未验证、未纳入报价；Docker 未安装、本指令全部不依赖 Docker。

## 交付什么

- 新模态：`00.ReadMe.html` + 编号目录（01.RawData…12.CellCellCommunication / 09.Deconvolution）+ 每目录 README + `98.SupFile`（方法学、版本、crosscheck 主张包、engine_reference.json）+ `99.Report`（report.html、methods_zh/en.md、figures.html）+ `MD5.txt` + `delivery.json` + `result_tree.html`。
- 旧模态：`0.SupFile…6.Report` 旧骨架交付包 + 报告 + 哈希 + 核对包（兼容保留）。
- 验收记录：每数据集四关证据（参考实现对照、已知真值、crosscheck ≥24 无 REFUTED、性能/内存预算）。

## 怎么报价（示例费率，可覆盖）

`omicsflow quote --samples 4 --analyses scrna,spatial,rnaseq --complexity standard`

| 分析 | 基础费 | 每样本 | 小计（CNY） | 工时模型 |
|---|---:|---:|---:|---:|
| scrna（单细胞；每样本=生物学样本数） | 4500 | 350 | 5900.00 | 13.0 h |
| spatial（空间；每样本=切片数） | 4500 | 0 | 4500.00 | 18.0 h |
| rnaseq | 1500 | 60 | 1740.00 | 5.0 h |
| **合计** |  |  | **12140.00** | **36.0 h**（另加额外专家工时） |

默认单价为可调整示例费率，不是市场报价；工时模型仅供参考。不包含测序、湿实验、耗材、税费、差旅与未列出的分析。


## T8 新增交付能力（2026-12-18）

- **报告 v2**：封面写页数与图数 + 模块核对清单；每模块核对条（红绿灯+文字）、图版面板字母 A/B/C、统一四行图注、解读留白；中英切换、A4 打印；方法学附录与数值核对/偏差明细。
- **离线交付浏览器**：交付包根目录 `00.ReadMe.html` / `result_tree.html`，左侧编号目录树、右侧图集/图版/表格/文本预览，双击即可打开，无 CDN/无外部请求。
- **图版册主题 `omicsflow_plate`**：R/Python 共用一份配置（字体、分类/连续/发散色板、线宽、面板字母、dpi/尺寸/图注模板），全部模态图件按同一主题重生成。
- **三客户场景实跑**：16S（222 样本，79 文件，34/34 VERIFIED，约 58 s，21,180 CNY/37.3 h）、bulk RNA-seq（12 样本，71 文件，24/24，约 56 s，2,220 CNY/7.0 h）、单细胞 PBMC3k（100 文件，21 图，99/99，约 51 s，4,850 CNY/10.75 h）；一页纸/报价/交付话术见 `docs/CLIENT_PLAYBOOK.md`。
- **借用优先**：L0–L2 底座/引擎均借用成熟开源件（FastAPI、PyDESeq2、scanpy、squidpy、R vegan/ALDEx2 等），台账/冒烟/正当性见 `docs/BORROW_LEDGER.csv`、`docs/OWN_CODE_JUSTIFICATION.md`。

## 边界与已知限制（必须如实告知）

- 不写生物学结论：报告只陈述计算输出；配体受体、轨迹/拟时序、去卷积标“探索性”。
- 数值核对只验证报告数字与数据文件一致，不证明分析方法或生物学结论正确。
- 已知偏差：`sc_pbmc3k` 2 项（marker Jaccard、逐细胞注释加权准确率）未达预登记阈值，阈值未放宽；`rnaseq_o19` 1 项（edgeR 显著集合不一致）；`sp_dlpfc` 只验证了 1 张切片（151673），规则原建议 2–3 张，且去卷积未实际运行（未提供单细胞参考）；空间配体受体在 gate 确定性模式下为 `not_run`（网络无关），独立运行探索性尝试 OmniPath。
- 旧 3 模态的第二档模块（16S 稀释曲线/NMDS/UPGMA/距离热图/ANOSIM/MRPP/LEfSe/随机森林/韦恩/相关性/PICRUSt2；代谢组 OPLS-DA/相关性；RNA-seq 独立 GO 点图/Network）与统一编号目录重排未做，见 `docs/DELIVERY_LAYOUT.md`（有 32 / 部分 4 / 无 17）。
- 16S 独立 CLI 无图库；Web 16S 内置示例仅跑通表级输出。
- 验证用公开数据与许可见 `docs/DATASET_PROVENANCE.md`；依赖许可与商用核对见 `THIRD_PARTY_LICENSES.md`（全部开源，无商业付费依赖；GPL/AGPL 仅独立调用，不拷代码进 MIT 核心）。
- 合规：客户/课题真实数据不读取、不通过任何模型传输。
