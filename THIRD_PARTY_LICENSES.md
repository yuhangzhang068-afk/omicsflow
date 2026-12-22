# 第三方依赖许可证与商用清单（THIRD_PARTY_LICENSES）

> 核对日期：2026-12-17。方法：`.venv-sc` 的 `importlib.metadata` 与 R `installed.packages()` 实查版本与许可证字段；npm 依赖见 `web/package.json`。原则：GPL/AGPL 包**只作为独立进程/运行时依赖调用**，不把其源代码复制进 MIT 核心仓库；对外分发环境或二进制前需按对应许可证再复核义务（尤其 GPL 的源码提供义务）。商业付费依赖：无（本清单全部为开源/免费许可）。

## Python 依赖（`.venv-sc`，Python 3.12.14）

| 包 | 版本 | 许可证 | 可商用 | 使用方式 | 备注 |
|---|---|---|---|---|---|
| scanpy | 1.12.6 | BSD-3-Clause | 是 | 运行时依赖 | scRNA/空间核心 |
| anndata | 0.13.5 | BSD-3-Clause | 是 | 运行时依赖 | 数据对象 |
| squidpy | 1.8.4 | BSD-3-Clause | 是 | 运行时依赖 | 空间邻域/配体受体（探索性） |
| scrublet | 0.2.3 | MIT（PyPI 元数据未填，源码许可 MIT） | 是 | 运行时依赖 | 双细胞检测 |
| harmonypy | 2.1.0 | GPL-3.0-or-later | 是（遵守 GPL） | **仅独立依赖调用，不拷代码** | 批次整合；不并入 MIT 核心源码 |
| leidenalg | 0.12.0 | GPL-3.0-or-later | 是（遵守 GPL） | **仅独立依赖调用，不拷代码** | Leiden 聚类 |
| igraph | 1.0.0 | GPL（GPL-2.0-or-later） | 是（遵守 GPL） | **仅独立依赖调用，不拷代码** | 图操作 |
| scikit-learn | 1.10.0 | BSD-3-Clause | 是 | 运行时依赖 | 聚类/PCA/指标 |
| pydeseq2 | 0.7.0 | MIT | 是 | 运行时依赖 | 伪批量差异表达 |
| gseapy | 1.3.2 | BSD-3-Clause | 是 | 运行时依赖 | 富集（离线 GMT） |
| fastapi | 0.168.1 | MIT | 是 | 运行时依赖 | Web API |
| uvicorn | 0.57.0 | BSD-3-Clause | 是 | 运行时依赖 | ASGI 服务器 |
| python-multipart | 0.0.34 | Apache-2.0 | 是 | 运行时依赖 | 上传解析 |
| plotly | 7.2.0 | MIT | 是 | 运行时依赖 | Python 侧 Plotly（前端交互图另见下） |
| adjustText | 1.4.0 | MIT | 是 | 运行时依赖 | 新增安装到 `.venv-sc` 供 `omicsflow demo` 使用 |
| pillow | 11.3.0 | MIT-CMU | 是 | 运行时依赖 | 图像处理 |
| remotezip | 0.12.6 | MIT | 是 | 运行时依赖 | 拉取 DLPFC 切片 |
| numpy / scipy / pandas / matplotlib / seaborn / jinja2 / formulaic | 见 `requirements-sc.lock` | BSD-3 / PSF / MIT | 是 | 运行时依赖 | 见 `docs/THIRD_PARTY.md` |

未安装（本轮未使用，不构成依赖）：`scvi-tools`、`celltypist`、`decoupler`、`pertpy`、`scCODA`。

## R 包（R 4.6.1，独立进程调用，GPL 包不拷代码进核心仓库）

| 包 | 版本 | 许可证 | 可商用 | 用途 |
|---|---|---|---|---|
| SingleCellExperiment | 1.34.0 | GPL-3 | 是（遵守 GPL） | 仅独立脚本 `scripts/scrna/reference_scran.R` 调用 |
| scran | 1.40.0 | GPL-3 | 是（遵守 GPL） | 独立参考实现（HVG/聚类对照） |
| scater | 1.40.2 | GPL-3 | 是（遵守 GPL） | 独立参考实现 |
| scDblFinder | 1.26.9 | GPL-3 | 是（遵守 GPL） | 双细胞参考对照 |
| SingleR | 2.14.2 | GPL-3 | 是（遵守 GPL） | 参考注释对照（celldex 1.22.0 GPL-3） |
| splatter | 1.36.0 | GPL-3 | 是（遵守 GPL） | 生成模拟真值数据（交付流程中调用） |
| muscat | 1.26.0 | GPL-3 | 是（遵守 GPL） | 伪批量参考（脚本备用；主引擎用 PyDESeq2） |
| BayesSpace | 1.22.0 | MIT | 是 | 独立 R 参考实现（空间域） |
| SpatialExperiment | 1.22.0 | GPL-3 | 是（遵守 GPL） | 独立 R 脚本调用 |
| spatialLIBD | 1.24.0 | Artistic-2.0 | 是 | 数据读取/参考 |
| STexampleData | 1.20.1 | MIT | 是 | 公开数据分发 |
| Seurat | 未安装 | GPL-3 | — | 本轮 Python 引擎即可，未使用 |

## Node / 前端（`web/`）

| 包 | 版本 | 许可证 | 可商用 | 用途 |
|---|---|---|---|---|
| plotly.js-dist-min | 2.x（lock 记录） | MIT | 是 | 前端交互图与自包含 HTML |
| vite | 5.4.21 | MIT | 是 | 构建工具（开发依赖） |
| typescript | 5.5.x | Apache-2.0 | 是 | 类型检查/构建（开发依赖） |
| playwright-core | 1.47.x | Apache-2.0 | 是 | E2E 测试（开发依赖，不随交付物分发） |


> 说明：`assets/fonts/NotoSansSC-Regular.otf` 为图件渲染用子集（GB2312 一级字 + 仓库/模板常见汉字，约 3,792 字、1.03 MB；SIL OFL 1.1 允许修改与再分发，许可证文本随附），缺字自动回退系统 PingFang SC；Web 端使用 `web/src/assets/fonts/*.woff2` 自托管完整分片。
## 字体与图标（T8 视觉/图件主题）

| 资产 | 版本/来源 | 许可证 | 随仓库位置 | 用途 |
|---|---|---|---|---|
| Source Serif 4（可变） | @fontsource/source-serif-4（Google Fonts 发行） | SIL OFL 1.1 | `web/src/assets/fonts/SourceSerif4-wght-*.woff2` | 网页/报告标题衬线体 |
| IBM Plex Sans / IBM Plex Mono | @fontsource/ibm-plex-sans、ibm-plex-mono | SIL OFL 1.1 | `web/src/assets/fonts/IBMPlex*.woff2`、`assets/fonts/IBMPlexSans[wdth,wght].ttf`（图件嵌入） | 网页正文/等宽数字；图件英文/数字 |
| Noto Sans SC / Noto Serif SC | @fontsource/noto-sans-sc、noto-serif-sc；`assets/fonts/NotoSansSC-Regular.otf` | SIL OFL 1.1 | `web/src/assets/fonts/Noto*.woff2`、`assets/fonts/NotoSansSC-Regular.otf`（图件嵌入） | 中文网页/图件 |
| 图标（35 个） | 子 Agent C 原创 SVG | 本项目 MIT | `web/src/icons.ts`、`docs/design/ICONS.md` | Web 全站；未使用任何第三方图标集 |
| 插画/空态线稿 | 子 Agent C 原创 SVG/组合 | 本项目 MIT | `web/src/ui.ts` | 空态；未使用素材站插画或占位人像 |

- 许可证全文：`assets/fonts/IBMPlexSans-OFL.txt`、`assets/fonts/NotoSansSC-OFL.txt`；前端 woff2 同许可证（SIL OFL 1.1）。
- 说明：字体文件按 SIL OFL 1.1 允许的方式再分发；Web 用 woff2 分片，图件用 NotoSansSC 子集（缺字回退系统字体），见 `docs/design/TOKENS.md`。

## 数据与外部服务

- 公开数据登记见 `docs/DATASET_PROVENANCE.md`；受控访问/隐私数据未下载。
- 空间配体受体独立运行尝试访问 OmniPath（公开 API，无需账号）；gate 确定性模式下固定为 `not_run` 不访问网络。
- 商业付费依赖：**无**。
