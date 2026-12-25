# 借用记录（第四批 O21–O26）

按 `../DOUBAO_COMMON_RULES.md` §7：每一步先搜候选（GitHub API / PyPI / 官方文档 / 已安装包的文档），
再写一条记录；没有这条记录，该步不算完成。星数、许可证、最近更新是 2026-12-14 的查询值
（GitHub REST `GET /repos/{owner}/{repo}` 与 PyPI JSON API，未登录；查询脚本是一次性命令，不入库）。

已查过的起点：`../BORROW_FINDINGS_20261214.md`（Claude Code 实查）。本文件在其基础上补充，
不重复它已写的内容，只补充新查到的候选与最终决定。

> O21、O22 两条是**实现之后补写**的：这两步开工时我没有先读第四批开头的"借用优先"硬要求，
> 代码已经提交（`b1777f8`、`3c5ed65`）才发现缺记录。候选与决定按事后实查如实写，
> 没有补做"先搜后写"的顺序，特此说明；O23 起按"先搜、再写记录、再实现"的顺序做。

## O21 图表修正（需求：火山图标签避让；坐标轴留边距；热图文字按亮度切换；富集条形图高度随基因集数缩放）

| 候选 | 许可证 | 星数 | 最近更新 | 归档 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|---|---|
| **adjustText** `Phlya/adjustText`（PyPI 1.4.0） | MIT | 1667 | 2026-06-08 | 否 | 能，`adjust_text(labels, x=, y=, ax=)` 直接把重叠的 `ax.text` 推开并画引线 | 17.7 KB 仓库；依赖 numpy / matplotlib / scipy（都已是我们的依赖） |
| textalloc `ckjellson/textalloc`（PyPI 1.2.4） | MIT | 126 | 2026-08-12 | 否 | 能，同类标签分配算法 | 12.0 KB 仓库；依赖 numpy / matplotlib / scipy |
| scverse/decoupler（PyPI 2.3.1） | BSD-3-Clause | 306 | 2026-12-08 | 否 | 部分：有绘图模块（`decoupler.pl`），但它的火山图是"自己先筛显著基因再画"，没有"任意散点 + 标签避让"的入口 | 101.9 KB 仓库；依赖 scanpy / anndata 一整套 |
| bioinfokit `reneshbedre/bioinfokit`（PyPI 2.1.4） | MIT | 364 | 2024-05-24 | 否 | 部分：有火山图，但 2024-05 后没有新版本 | 0.8 KB 仓库；依赖 statsmodels / scipy |
| gseapy 自带 `barplot`（PyPI 1.3.2，已是依赖） | BSD-3-Clause | 724 | 2026-11-28 | 否 | 不能满足本次的条形图需求（见下） | 已是依赖，零增量 |

**选择与理由**

- 标签避让：采用 **adjustText 1.4.0**，按 §7.3 第一顺位"直接作为依赖"：`pyproject.toml` / `requirements.txt`
  钉版本，`docs/THIRD_PARTY.md` §1 登记（MIT、地址、用途、是否并入＝否）。
  任务清单 O21 与 Gemini 评审都点名要它；它是这个需求里最成熟、最常用的实现。
  接入后删掉了原来手写的"逐个 `ax.annotate`"循环，只保留 `ax.text` 生成标签再交给 `adjust_text`（小重构，不是堆叠）。
- 坐标轴边距（`AXIS_MARGIN = 0.10`，`ax.margins`）与热图文字按亮度取色（`0.2126R + 0.7152G + 0.0722B > 0.5`
  用深色字，否则白字）：matplotlib 原生 API 已有，不引入任何库。
- 富集条形图高度 `max(2.2, 0.7 × 基因集数)`：这是对**已有** `enrichment_barplot` 的一行改动，不是新增图种。

**没选的为什么没选**

- textalloc：功能等价、许可证等价，但星数与使用面远小于 adjustText（126 对 1667），
  且 adjustText 已是评审与 任务清单 指定项；没有做两套小样对比（不是"不确定怎么选"的情形）。
- decoupler：需要 scanpy / anndata 全套依赖（与 PyDESeq2 + gseapy 的轻量栈不符），
  且它的火山图不暴露"任意散点 + 标签避让"的接口，替换不了 `volcano_plot`。
- bioinfokit：2024-05 之后没有更新，按 §7.5 的活跃度要求只当参考。
- gseapy `barplot`：已读它装在 `.venv` 里的文档，签名是
  `barplot(df, column='Adjusted P-value', group=None, title='', cutoff=0.05, top_term=10, ax=None,
  figsize=(4, 6), color='salmon', ofname=None, wrap_width=None, **kwargs)`。
  它按 `column` 画无符号的条（默认 Adjusted P-value），颜色按 `group` 分组，`cutoff` 只对
  Adjusted P-value / P-value / NOM p-val / FDR q-val 生效；而我们的条形图要画**有符号的 NES**
  并按正负上红蓝（报告图注写明了这一点），选条规则也是我们自己的（按 FDR 与 |NES| 取前若干条）。
  换过去会丢掉有符号配色与选条规则，还要让 `enrichment_barplot(labels, nes, out)` 这个
  引擎无关、被单测直接调用的接口去依赖 gseapy 的结果表列名。结论：本次不替换，保留为后续候选。

**未按 §7.3 第三顺位以下行事时需要的说明**：边距与亮度取色属于"matplotlib 原生 API 已直接满足"，
不是自己造算法；条形图高度是对已有函数的一行修改。Claude Code 在
`../BORROW_FINDINGS_20261214.md` 里写的"先改用 gseapy 的绘图"已实查并按上面的理由不采纳，
请 Claude Code 复核这条结论。

## O22 报告版式（需求：顶部"数值核对"徽章；第 8 节折叠块；Top 表显著行浅底色；可复现命令代码块样式与按 `\` 换行）

| 候选 | 许可证 | 星数 | 最近更新 | 归档 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|---|---|
| 原生 `<details>` / `<summary>`（HTML 标准） | —（平台能力） | — | — | — | 能，折叠块不需要任何库 | 0 |
| Simple.css `kevquirk/simple.css` | MIT | 5031 | 2026-07-19 | 否 | 间接：classless 样式表，能给徽章/表格/代码块一套现成样式 | 仓库 0.4 KB，压缩后样式约 4–5 KB |
| sakura `oxalorg/sakura` | MIT | 4393 | 2026-04-07 | 否 | 间接，同上 | 约 3 KB |
| new.css `xz/new.css` | MIT | 4046 | 2026-11-10 | 否 | 间接，同上 | 约 5 KB |
| Open Props `argyleink/open-props` | MIT | 5605 | 2026-10-11 | 否 | 间接：CSS 变量（间距、圆角、色阶） | 仓库 54.3 KB；全量变量压缩后约 20 KB |
| Bootstrap `twbs/bootstrap` | MIT | 175190 | 2026-12-12 | 否 | 能，但要引整套样式 | 仓库 325.4 KB；`bootstrap.min.css` 约 230 KB |
| Tailwind `tailwindlabs/tailwindcss` | MIT | 99155 | 2026-12-09 | 否 | 能，但要构建步骤 | 仓库 112.1 KB；需要 Node 构建链 |
| tablesort `tristen/tablesort` | MIT | 1144 | 2026-12-12 | 否 | 与本步无关：它替换的是表格排序脚本，而排序不在 O22 的四项需求里 | 仓库 0.7 KB；压缩后约 3 KB |

**选择与理由**

- 折叠块：用**原生 `<details>`/`<summary>`**（零依赖、零体积），并加一段 `beforeprint` 钩子让打印时自动展开。
- 徽章、显著行底色、代码块样式：都是 3–6 行 CSS。没有引入样式框架（理由见下）。
- 命令按 `\` 换行：自己写的 `_wrap_command`（约 20 行），因为它要遵守两条我们自己的约定：
  选项与它的值不拆开；按等宽显示宽度计（中文占两列）。

**没选的为什么没选**

- Simple.css / sakura / new.css：都是 classless 样式表，一旦内嵌会重写整份报告的字体、间距、
  表格与代码块外观。Gemini 评审明确要求"新配色只在新增改动里遵循，不大面积重写旧样式"，
  与之冲突；而且报告的卖点是单文件（355 KB），内嵌一份与现有样式冲突的框架并不省代码。
- Open Props：本次新增的令牌只有 3 个颜色（通过青 `#0d9488`、失败红、跳过灰）加一个圆角与一行
  `tabular-nums`；内嵌全量变量（约 20 KB，报告体积 +6%）换 4 个值不划算。
- Bootstrap / Tailwind：体积或构建链代价远超收益，Tailwind 还需要 Node 构建步骤（我们的报告是纯 Jinja2 渲染）。
- tablesort：O22 的四项需求不含表格排序，现有排序脚本原样保留；tablesort 记为后续步骤的候选。

**未按 §7.3 第三顺位以下行事时需要的说明**：徽章/底色/代码块属于"手写 CSS"（第四顺位）。
前面三顺位为什么不行：没有可 pip/npm 安装的"报告徽章"组件；并入第三方文件会与现有样式冲突或体积不合算；
借实现重构（Open Props 变量）对 4 个值来说是负收益。请 Claude Code 复核。

## O23 多因素设计（需求：`design.yaml` 支持 `covariates`，公式 `~ covariate1 + ... + condition`；`Design.validate()` 检查协变量列存在、无缺失、不与分组完全混杂；报告写出实际公式）

先搜后写：下面是实现之前查的。

| 候选 | 许可证 | 星数 | 最近更新 | 归档 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|---|---|
| **PyDESeq2 设计公式** `scverse/PyDESeq2` 0.7.0 | MIT | 774 | 2026-12-13 | 否 | 能：`DeseqDataSet(counts, metadata, design="~ time + treatment")` 原生支持多因素；`DeseqStats(contrast=[variable, target, reference])` 不变 | 已是依赖，零增量 |
| **formulaic** 1.2.2 `matthewwardrop/formulaic` | MIT | 469 | 2026-08-12 | 否 | 能：`model_matrix("~ time + treatment", data)` 直接给出设计矩阵，秩检查只要比较列数与 `numpy.linalg.matrix_rank` | 已随 PyDESeq2 装在 `.venv`；我们要直接 import，所以补进 `pyproject.toml` 并钉版本 |
| formulaic-contrasts 1.0.0 | BSD-3-Clause | — | — | 否 | 能（PyDESeq2 实际用它建设计矩阵与对比），但它是为"对比"封装的，秩检查只需要 formulaic | 已装；不直接依赖 |
| patsy 1.0.3 `pydata/patsy` | PyPI 写 BSD-2，GitHub license 字段是 NOASSERTION | 992 | 2026-11-23 | 否 | 能，但与 PyDESeq2 的公式后端不是同一套，且许可证字段要人工核实 | 需新增依赖 |
| statsmodels `statsmodels/statsmodels` | BSD-3-Clause | 11805 | 2026-12-13 | 否 | 部分：有公式接口，但不是 DESeq2 的设计矩阵 | 需新增依赖 |
| R 的 DESeq2 / edgeR / limma | 各自 | — | — | 否 | 能 | 语言栈不同，本项目不引入 R |

**选择与理由**

- 设计公式：**直接用 PyDESeq2 已有的 `design` 字符串接口**（第一顺位"直接作为依赖"）。引擎里
  `_design_formula(variable, blocking)` 本来就支持多个协变量（`~ b1 + b2 + variable`），
  所以引擎不需要新公式逻辑；我们只把 `design.yaml` 的 `covariates` 传到 `contrasts.yaml`
  的 `blocking_factors`。
- 完全混杂检查：**用 formulaic 构造设计矩阵 + numpy 求秩**（第一顺位"直接作为依赖"）。
  这与 PyDESeq2 用的是同一个公式后端，秩亏即共线；再配两条可读的预检查（协变量每个水平只对应一个
  分组水平 / 每个分组水平只对应一个协变量水平），报中文错误并给出交叉表。
- 小重构（§7.4）：把引擎里的 `_design_formula` 移到 `omicsflow/inputs.py` 改名 `design_formula`，
  引擎改为 import，全仓库只留一份公式构造；`build_contrasts` 的 `blocking_factors`
  从"单个批次列"改为"全部协变量（批次列在前）"。

**没选的为什么没选**

- patsy：许可证字段在 GitHub 上是 NOASSERTION（PyPI 写 BSD-2），按 §7.5 要先人工核实；
  而且再引一套公式解析会与 PyDESeq2 的后端并存（违反 §7.4）。
- statsmodels：不是 DESeq2 的设计矩阵，且要新增依赖。
- formulaic-contrasts：秩检查用不到它的对比封装。
- R 方案：语言栈不同。

**实测对比（O19 规模数据，12 个 WT 样本，`treatment` 为主因素、`time` 为协变量）**：
加与不加 `time` 的显著基因数见 `docs/BENCHMARK_SCALE.md` 与 `PROGRESS.md` 的 O23 记录。

## O24 基因集可选（需求：增加人源 Hallmark 与 `--organism mouse|human`；报告写明所用基因集与物种；演示仍默认小鼠）

先搜后写：下面是实现之前查的。

**许可证核实（必做项）**：读的是 MSigDB 官方许可页
`https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp`（2026-12-14 用 curl 取原文）。原文要点：

- "These license terms apply to MSigDB versions v6.0 to v7.5.1, and v2022.1 and above."
- "The contents of MSigDB are protected by copyright (c) 2004-2025 Broad Institute, Inc.,
  Massachusetts Institute of Technology, and Regents of the University of California, subject to the
  terms and conditions of the Creative Commons Attribution 4.0 International License."
- "Some MSigDB gene sets are distributed with further restrictions"：KEGG MEDICUS（CC BY-SA 4.0）、
  KEGG legacy、BioCarta、STKE——原文写明这些都在 **C2 / M2** 集合里（按 `KEGG_` / `BIOCARTA_` / `ST_` 前缀识别）。
  Hallmark 属于 H 集合，**不在**附加限制之列；下载后的文件里 50 个基因集全部是 `HALLMARK_` 前缀，已核对。

| 候选 | 许可证 | 星数 | 最近更新 | 归档 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|---|---|
| **MSigDB 官方 2023.2.Hs** `h.all.v2023.2.Hs.symbols.gmt` | CC BY 4.0（已读许可原文） | —（Broad 官方数据站） | 文件 Last-Modified 2023-11-04 | 否 | 能：本身就是 GMT | 48,690 B，零依赖 |
| MSigDB 2024.1.Hs `h.all.v2024.1.Hs.symbols.gmt` | CC BY 4.0 | — | 2024-08-09 | 否 | 能 | 48,690 B |
| MSigDB 2023.1.Hs `h.all.v2023.1.Hs.symbols.gmt` | CC BY 4.0 | — | 2023-03-03 | 否 | 能 | 48,649 B |
| nf-core/test-datasets（我们现有小鼠 GMT 的来源） | 仓库 MIT；数据 CC BY 4.0 | — | — | 否 | 没找到人源 Hallmark：探测的 4 个路径都是 404 或超时 | — |
| gseapy `get_library(name, organism='Human', ...)` | BSD-3-Clause（gseapy） | 724 | 2026-11-28 | 否 | 不能：运行时从 Enrichr 服务器下载，与"全程离线"冲突；Enrichr 各库许可不一 | 已是依赖，但要联网 |
| MaayanLab/blitzgsea | Apache-2.0 | 71 | 2026-10-02 | 否 | 不能：另一套 GSEA 实现，自带基因集库的许可另算 | 需新增依赖 |
| msigdbr（R / Bioconductor） | **未核实**（页面取到 11,679 B，正文里没有 License / Version 字段） | — | — | — | 不能：需要 R | — |
| scverse/decoupler | BSD-3-Clause | 306 | 2026-12-08 | 否 | 不能：取 MSigDB 要联网 | 需 scanpy 全套 |

**选择与理由**

- 人源基因集：用 **MSigDB 官方 2023.2.Hs 的 `h.all.v2023.2.Hs.symbols.gmt`**（第一顺位"整体并入数据文件"，
  保留版权与许可声明）。48,690 B ≤ 2 MB，入库到 `omicsflow/datasets/h.all.v2023.2.Hs.symbols.gmt`；
  下载地址、sha256 `8ff1f036f0988c99d42cf9e5ea24d355f10b8ece5e0d4f6edf26a0458f480780`、体积、
  许可结论与版权人登记在 `omicsflow/datasets/hallmark_registry.json` 与 `docs/THIRD_PARTY.md` §3。
- `--organism mouse|human`：自己写的选项框架（几十行），因为它只是"选哪个内置 GMT"；
  gseapy 的 `organism` 参数是给 Enrichr 在线库用的，与离线 GMT 无关，借不到现成件。
  物种与基因集标签按**文件内容（sha256）**识别，而不是按路径：这样演示（显式给 `--gmt`）也能在报告里
  写明"小鼠 Hallmark"，而自定义 GMT 会如实写"物种未声明"。

**没选的为什么没选**

- 2024.1.Hs / 2023.1.Hs：同一发布线的不同版本；任务清单 点名 `h.all.v2023.*`，取该发布线里最新的 2023.2。
- nf-core/test-datasets：没有找到人源 Hallmark（只探测了 4 个可能的路径，没有做全仓库搜索）。
- gseapy `get_library`：要联网。
- blitzgsea / decoupler / msigdbr：见上表。

**未验证**：人源 GMT 只在下载后核对了字节数、sha256、基因集数（50）、前缀（全 `HALLMARK_`）与
基因数范围（32–200）；**没有**在真实人源数据上跑过富集（我们没有合规的人源数据）。

## O25 Top 基因热图（需求：`4.Differential/plots/` 增加 Top 30 差异基因的标准化表达热图，按 padj 取、行标准化、列按分组排序；报告第 3 节加入）

先搜后写：下面是实现之前查的；`../BORROW_FINDINGS_20261214.md` 已列的三个候选（seaborn、marsilea、
PyComplexHeatmap）我重新核实了仓库元数据（GitHub API，2026-12-14），并补了两个候选。

| 候选 | 许可证 | 星数 | 最近更新 | 归档 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|---|---|
| **seaborn** `sns.heatmap` | BSD-3-Clause | 14,147 | 2026-10-08 | 否 | 能：矩阵热图 + 色条 + 可传 `ax` | +1 个依赖（0.13.2，~1.3 MB）；它要的 pandas / numpy / matplotlib 已在，scipy 也已在 |
| marsilea `Heatmap` | MIT | 335 | 2026-12-05 | 否 | 能：自带画布、标签与图例 | +1 个依赖（0.8.2）；自带布局体系，和我们其余图（共用 `ax` 与 `_save`）不是一路 |
| PyComplexHeatmap `ClusterMapPlotter` | MIT | 410 | 2026-10-22 | 否 | 能：分组注释条与图例开箱即用 | +1 个依赖（1.8.5，仓库 405 MB 含示例数据）+ 需 scipy；API 较重 |
| gseapy 自带 `heatmap` | BSD-3-Clause（gseapy 已是依赖） | 724 | 2026-11-28 | 否 | 能画，但样式写死：刻度字号 14、x 标签旋转 90°、标题 20 号粗体、色阶按 2–98 百分位（不是对称），也没有分组条 | 0（已是依赖） |
| matplotlib `imshow`（仓库现有 `sample_distance_plot` 的做法） | matplotlib licence | — | — | — | 能 | 0，但属于"自己写"，排在最后 |
| scanpy `pl.matrixplot` | BSD-3-Clause | — | — | 否 | 能 | 要装 scanpy 全套，排除 |

**小样对比（§7.6）**：用演示数据（30 基因 × 6 样本，行 z 分数，`RdBu_r`）各画一张，
脚本 `.cache/o25_compare.py`，图在 `.cache/o25_samples/`（不入库），四张都逐张看过：

- seaborn：版面干净，色条、网格线、旋转标签都可控，传 `ax` 就能沿用我们的字体与 `_save`。
- marsilea：布局最紧凑、标签在左/上，但色条与主图的间距、字号要按它的画布调，改起来不直观。
- PyComplexHeatmap：分组色条 + 图例最好看，但两个参数在小样里就报错（`anno_simple` 的颜色字典要传
  `colors=` 而不是 `cmap=`；`cbar_kws` 不被接受），说明 API 细节多。
- gseapy：零成本，但行序被翻转（y 轴向上）、字号与旋转写死、色阶不对称，和报告里其它图不一致。

**选择与理由**

- 采用 **seaborn 0.13.2 作为依赖**（第一顺位"直接作为依赖"，钉版本），用 `sns.heatmap(z, ax=…)` 画
  热图与色条；分组色条用 `gridspec` 自己画（约 10 行），因为 seaborn 的 `col_colors` 不带分组标签，
  而"列按分组排序"之后还需要在色条上方写出组名。色阶用矩阵里 |z| 的最大值对称取（不截断），
  免得在图注里多写一个"截断到 ±2"的数字。
- 没选的为什么没选：
  - marsilea / PyComplexHeatmap：都要新增依赖，且自带布局体系，与我们"共用 `ax` + `_save` + 同一套字体"
    的做法不一致；PyComplexHeatmap 还更重。
  - gseapy 自带 `heatmap`：零成本但样式写死，要用就得在它画完之后再改坐标轴，等于和借来的件打架。
  - matplotlib `imshow` 自己写：能画，但按 §7.3 排在最后，前面的 seaborn 直接可用。

**报告文字的约束**：图注写成"Top 差异基因标准化表达热图：{target} vs {reference}（行 z 分数，列按分组排序）"，
不含任何数字——crosscheck 包里没有覆盖"热图取了多少个基因"的主张，按 任务清单 的要求不往报告文字里加新数字；
基因数只体现在图里。

## OP 1.1 项目模型与运行清单（需求：标准项目目录；全部参数写进一个 YAML；运行清单含版本、参数、哈希、时间、环境；同一输入同一清单重跑输出逐字节一致）

2026-12-16 用 PyPI JSON（`info.license_expression` / `classifiers`）核的许可证；GitHub API 本轮余量不足 20 次/小时，星数没有逐一再查（不影响选用，候选的取舍看的是能不能直接用、依赖代价）。

| 候选 | 许可证 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|
| snakemake 9.27.2 | MIT | 部分：工作流 + 参数 + 报告，但要求把流程写成 Snakefile，我们的步骤是 Python 函数 | 新依赖树很大（几十个包），且要实现 Snakefile 与 R/conda 规则 |
| cwltool 3.3（PyPI 元数据） | Apache-2.0 | 部分：CWL 描述与 provenance | 新依赖树大，要写 CWL 文档；我们的流程没有异构执行的需求 |
| doit 0.37.0 | MIT | 部分：任务依赖 + 基于参数/文件哈希的"已完成则跳过" | 轻（无重依赖），但不提供"参数文件 + 运行清单"模型，清单仍得自己写 |
| luigi 3.8.1 | Apache-2.0 | 部分：任务图 | 引入 scheduler/worker 概念，对单机单流程过重 |
| prov 3.3.1 | MIT | 能：W3C PROV 导出 | 表达力强但结构复杂（RDF/JSON-LD），读者看不懂；我们只需要一份扁平 JSON 清单 |
| dvc 3.67.1 | Apache-2.0 | 部分：`dvc.yaml` + `dvc.lock`（哈希、阶段） | 重：要 `.dvc` 缓存、git 集成，交付包里多出 dvc 元数据 |
| pydantic 2.14.4（已在 `.venv`，经 gseapy→pydantic-settings 间接装入） | MIT | 能：`project.yaml` 的 schema 与字段级报错（`extra="forbid"` + 中文 validator） | 0 个新包；只需把它写进 `pyproject.toml` 的直接依赖（本来就在锁文件里） |
| jsonschema 4.26.0 | MIT | 能：JSON Schema 校验 | +1 个新包，且还要手写一份 schema 文件；错误文案是英文路径，还得再包一层中文 |
| cookiecutter 2.7.1 | BSD-3-Clause（PyPI 分类器确认） | 部分：生成项目目录骨架 | 交互式模板引擎；我们只有 5 个固定子目录 + 一份 YAML，模板反而比一个 `mkdir` 难维护 |

**选择与理由**

- 不引工作流引擎（snakemake/cwltool/luigi/dvc）：本波次的流程是固定的 4 个阶段、纯 Python 调用；引入引擎等于把 `demo`/`project run` 的代码重写成规则文件，收益只是"别人也有这个组件"，代价是新的依赖与新的失败面。
- 用 **pydantic** 定义 `omicsflow.project/1` 的 `Project` 模型（`extra="forbid"`，字段 validator 抛中文消息），加载 `project.yaml` 时得到带字段路径的中文错误；把它加入 `pyproject.toml` 依赖（0 个新安装包）。
- 运行清单 `run_manifest.json` 自己写（约 80 行）：版本取 `omicsflow.__version__`，参数存整份 `project.yaml`，哈希复用 `deliver.sha256_file`，时间取 `project.yaml` 的 `created`/`completed`，环境取新的 `omicsflow/environment.py`。
- 逐字节一致（"可复现模式"）：`deliver(created=...)`、`refresh(..., timestamp=...)`、`run_differential(..., reproducible=True)`、`run_enrichment(..., reproducible=True)`、`crosscheck.run(..., reproducible=True)`、`write_run_record(..., recorded=...)` 在项目运行里把时间戳/耗时钉死；`crosscheck` 自己写进 `verify_report.json` 的 `receipt.generated` 由项目运行规范化为 `created`（清单里注明）。
- 没选的为什么没选：见上表"能否直接满足"；`doit` 的指纹跳过思想可以借，但它的任务定义要另写一份 `dodo.py`，与 `project.yaml` 重复。

**未验证**：PyDESeq2 / matplotlib PNG 在两次独立进程里是否字节一致——用验收测试实测（1.1 的验收测试里比较两次运行的整个 `results/` 与 `work/`）。

## OP 1.2 环境锁（需求：Python 依赖锁定、R 依赖用 renv 锁定、记录系统信息；干净克隆一条命令还原）

| 候选 | 许可证 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|
| uv 0.12.10（本机已有 `~/.local/bin/uv`） | MIT OR Apache-2.0（PyPI `license_expression`） | 能：`uv pip compile --generate-hashes` 产出 pip 兼容的带哈希锁文件；`uv venv` 建环境 | 0 个 Python 依赖（是外部二进制，不在 `.venv` 里） |
| pip-tools 7.7.0 | BSD-3-Clause | 能：`pip-compile --generate-hashes` → 带哈希 requirements | 需装 pip-tools 及其依赖；uv 已在本机且更快 |
| conda-lock 4.1.0 | MIT | 能：跨平台 lock | 重（conda/mamba 生态），我们不用 conda |
| pixi 1.0.1 | Apache-2.0 | 能：`pixi.lock` 一条命令 `pixi install` 还原 | 又一个包管理器；锁文件格式与 pip 不兼容，本机没有 pixi |
| poetry 2.5.3 | MIT | 能：`poetry.lock` | 要装 poetry，还要把 `pyproject.toml` 改成 poetry 格式；现有 pip 风格的 `requirements.txt` 与 `.venv` 流程要改 |
| pdm 2.29.8 | MIT | 能：`pdm.lock` | 同上，多一个包管理器 |
| pipenv 2026.13.1 | MIT | 能：`Pipfile.lock` | 同上 |
| renv 1.3.1（CRAN） | MIT + file LICENSE（CRAN DESCRIPTION 已核） | 能：`renv.lock` 记录 R 版本与包版本，`renv::restore()` 还原 | R 包，装进项目本地库（不写系统库）；本轮 0 个 R 包，锁文件只记 R 版本 |

**选择与理由**

- Python：**uv** 生成 `requirements.lock`（pip 兼容、逐包 sha256），`scripts/bootstrap.sh` 一条命令：`uv venv` → `uv pip install --require-hashes -r requirements.lock` → `uv pip install --no-deps -e .`。保留 `requirements.txt`（`pip freeze`，给人看），新增 `requirements.lock` 给人装。
- R：装 renv 到仓库内 **`.cache/renv_lib`（生成时）**，用它 `renv::snapshot` 产出根目录 `renv.lock`（R 4.6.1，`Packages: {}`，波次 2 加 DESeq2/edgeR 时再补）；`scripts/bootstrap_r.R` + `renv::restore(library=".Rlibrary")` 还原到项目内库，不写系统库、不改全局配置。
- 系统信息：新增 `omicsflow/environment.py`（Python、平台、机器、CPU 数、R 版本、关键包版本），`omicsflow env` 打印 JSON，运行清单也写同一份。
- 没选的为什么没选：poetry/pdm/pipenv/pixi/conda-lock 都要再引入一个包管理器，而本机已有 uv 且 uv 的锁文件是标准 requirements 格式（`pip install --require-hashes -r` 也能用）；pip-tools 是纯储备，功能与 uv 重叠。

## OP 1.3 输入校验层（需求：样本表与矩阵一致性、重复 ID、缺失值、设计可估计性、重复数过低时拒绝或警告；15 种坏输入逐一明确报错不崩溃）

| 候选 | 许可证 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|
| pandera 0.36.0 | MIT | 部分：DataFrame Schema（列类型、范围、唯一、非空） | +1 新包（连带若干）；能查矩阵本身，但"对比定义/设计矩阵秩/样本列对照"这些跨表语义仍要手写 |
| frictionless 5.21.0 | MIT | 部分：Table Schema 校验 | +1 新包；面向表格文件结构，不懂我们 `Contrast`/`Design` 的语义 |
| great_expectations 1.25.0 | Apache-2.0 | 部分：期望套件 + 数据文档 | 很重（wheel 5.7 MB，几十个依赖），数据文档/云端那套我们用不上 |
| pydantic 2.14.4（已在 `.venv`） | MIT | 能：校验 `project.yaml`/`design.yaml` 的结构与取值域 | 0 个新包（1.1 已列为直接依赖） |
| jsonschema 4.26.0 | MIT | 能：JSON Schema 校验 | 新包，schema 文件另写 |
| marshmallow 4.4.0 | MIT | 能：字段校验 | 新包，没有比 pydantic 多出的能力 |
| voluptuous 0.16.0 | BSD-3-Clause | 能 | 同上 |
| cerberus 1.3.8 | ISC | 能 | 同上 |
| 现有 `inputs.py` 手工校验（已是项目做法） | 本项目 MIT | 能：已有分组/协变量/混杂/秩检查，错误是中文 | 0；要补的是"错误码 + 严重级别 + 位置"这层壳 |

**选择与理由**

- 新增 `omicsflow/validation.py`：把 `inputs.py` 已有的检查与新检查（矩阵形状、重复基因 ID、非数值/NaN/负值、样本列一致性、多余样本列、重复数过低、alpha 越界、富集参数、GMT 存在性）统一成 `Issue(code, severity, message, hint, where)`；严重级别 `error`（拒绝）/`warning`（继续但记入清单与日志）。`omicsflow validate --dir` / `project validate` 打印列表并返回分级退出码。
- 没有引 pandera / frictionless / great_expectations：它们面向 DataFrame 列的局部约束，本项目 15 种坏输入里超过一半是跨表语义（对比水平、参考=目标、设计不满秩、样本表与矩阵列对照），用库仍得自己写同样的检查；核心数值检查直接复用 `inputs.py` 与 `engine_pydeseq2.load_counts` 的现有报错，避免两处判断漂移。
- 没选的为什么没选：见上表；pydantic 只用于 `project.yaml` 结构校验（1.1），不重复造 DataFrame 校验器。

## OP 1.4 断点续跑、幂等、结构化日志、错误分级（需求：中途杀进程后续跑结果与一次跑完一致；错误分可恢复/需人工/致命）

| 候选 | 许可证 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|
| joblib 1.6.0（已在 `.venv`，scikit-learn 的依赖） | BSD-3-Clause | 部分：`Memory` 按函数参数哈希缓存返回值 | 0 新包；但它以参数值为键、把结果 pickle 到自己的缓存目录，不认"输入文件哈希 + 参数文件"也不管输出文件是否还在；换来的不透明缓存目录不适合作为交付中间目录 |
| diskcache 5.6.4 | Apache-2.0 | 部分：KV 缓存（SQLite） | 新包；仍要自己写阶段指纹与输出校验 |
| filelock 4.6.1 | MIT | 能：跨进程锁 | 新包；单个项目目录顺序执行用不上锁 |
| portalocker 4.4.2 | BSD-3-Clause | 能：文件锁 | 同上 |
| tenacity 9.2.1 | Apache-2.0 | 能：重试 | 我们不重试（重试会把坏输入反复撞上去）；不需要 |
| snakemake / doit（见 1.1） | MIT | 能：失败后续跑（按输出文件存在） | 引擎级引入，见 1.1 |
| structlog 26.1.0 | Apache-2.0 | 能：结构化日志 | 新包；我们只需要一种格式（JSONL）+ 一个控制台格式 |
| loguru 0.8.0 | MIT | 能：日志 | 新包；与 stdlib logging 二选一 |
| python-json-logger 4.2.0 | BSD-2-Clause | 能：stdlib logging 的 JSON Formatter | 新包；formatter 只有约 15 行 |
| stdlib `logging` + `json` | PSF | 能：JSONL 日志、分级 | 0 |

**选择与理由**

- 新增 `omicsflow/errors.py`：`Severity`（`recoverable` 可恢复 / `needs_human` 需人工 / `fatal` 致命）、`OmicsFlowError(code, severity, hint, exit_code)`，现有 `InputError`/`EngineError`/`EnrichmentError`/`DeliveryError`/`ReportError`/`ClaimsPackError`/`CrosscheckError`/`DemoError` 全部改为继承它；`cli.main` 捕获后打印一行分级错误 + 提示 + 日志位置，`--debug` 才打堆栈。退出码：0 成功、2 用法、3 需人工、4 可恢复、5 致命。
- 结构化日志用 stdlib `logging` + 一个 15 行的 JSON formatter，写 `<project>/logs/run.jsonl`（每行 `{"ts","level","event","stage","project","message",...}`）。
- 断点：每个阶段算指纹 `sha256(版本 + 阶段参数 + 上游输出文件哈希)`，写 `<project>/.stages/<stage>.json`；阶段输出先写 `<target>.tmp` 再原子改名；`--resume` 只在指纹一致且输出文件哈希都对得上时跳过。测试用环境变量 `OMICSFLOW_INTERRUPT=<stage>:before|after` 在阶段内 `os._exit(75)` 模拟被杀，再续跑比对。
- 没选的为什么没选：joblib.Memory 的缓存键与生命周期不受我们控制，且缓存目录不在交付/中间产物里可见；diskcache/filelock/portalocker/tenacity/structlog/loguru/python-json-logger 都是为同样的功能加新包，而 stdlib 方案约 60 行且没有新依赖。

## OP 1.5 CLI 与可选本地 API、版本号与变更记录、发布流程（需求：版本、清单、报告三处版本号一致）

| 候选 | 许可证 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|
| argparse（stdlib，已在用） | PSF | 能：现有 7 个子命令 + 新增 `project/validate/version/env/serve` | 0 |
| click 8.5.1 | BSD-3-Clause | 能 | 新包；重写现有 7 个子命令的解析，无功能收益 |
| typer 0.29.3 | MIT | 能 | 依赖 click + 类型注解重写 |
| rich 15.0.0 | MIT | 能：彩色帮助 | 新包；只影响观感 |
| http.server（stdlib） | PSF | 能：`omicsflow serve` 本地只读 API（`/health` `/version` `/manifest` `/validate`），只绑 127.0.0.1 | 0 |
| flask 3.1.3 | BSD-3-Clause | 能 | 新包 + 其依赖；本地单机只读端点用不上 |
| fastapi 0.168.1 | MIT | 能 + OpenAPI | 新包 + uvicorn/pydantic 等，需再起 ASGI 服务 |
| bump2version 1.0.1 | MIT | 能：改版本号 | 新包；只有一个版本号字段 + 一处 `__init__`，用 `__init__` 作单一来源（pyproject 动态读）即可 |
| bumpver 2026.1132 | MIT | 能 | 同上 |
| towncrier 26.9.0 | MIT | 能：从新闻碎片生成 CHANGELOG | 要维护 `newsfragments/` 目录；单人仓手写 CHANGELOG 更直接 |
| commitizen 4.20.1 | MIT | 能：改版本 + CHANGELOG | 新包 + 提交规范配置；我们已有提交格式约定 |
| setuptools-scm 10.3.4 | MIT | 能：从 git tag 生成版本 | 没打 tag 的历史要改；且版本要写进报告与清单，git 派生版本在无 `.git` 的安装里会退化 |

**选择与理由**

- CLI 继续 **argparse**（零新依赖），新增子命令：`project init|validate|run|status`、`validate`、`version`、`env`、`serve`。
- 版本号单一来源 `omicsflow/__init__.py` 的 `__version__`；`pyproject.toml` 改为 `dynamic = ["version"]` + `[tool.setuptools.dynamic] version = {attr = "omicsflow.__version__"}`，安装后的 wheel 元数据、`delivery.json`、报告页脚、运行清单都从这里取。版本升到 **0.2.0**。
- 变更记录 `CHANGELOG.md`（Keep a Changelog 格式）；发布流程 `docs/RELEASE.md`；`scripts/release_check.py` 做三处一致性检查（`__version__`、`pyproject` 动态版本、`CHANGELOG` 是否有当前版本的条目；报告/清单由单测在运行结果上断言）。
- 本地 API 用 stdlib `http.server`（`omicsflow serve --project <dir>`，只绑 `127.0.0.1`，只读：`/health` `/version` `/manifest` `/validate`），不引 flask/fastapi。
- 没选的为什么没选：click/typer/rich 只换 CLI 写法；flask/fastapi 为 4 个只读端点引入整条 Web 依赖；bump2version/bumpver/commitizen/towncrier/setuptools-scm 都是为"改一个字符串 + 检查一致性"引入工具链。

## OP 2.2 样本级 QC（需求：计数矩阵层面的样本级 QC 与"不建议交付"判定，上游 FASTQ/BAM 不存在时也能用）

| 候选 | 许可证 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|
| MultiQC 1.35（本机另有 Day1 用过的版本） | GPL-3.0 | 不能：只汇总 FastQC/STAR/Salmon 等工具的日志，输入是计数矩阵时没有可汇总的 QC 日志；且只打包不判定"不建议交付" | 已在外部流程中使用，不并入 |
| Qualimap 2.3 | GPL-2.0 | 不能：输入是 BAM，算比对率/覆盖度；计数矩阵没有 BAM | 外部可执行 |
| RSeQC | GPL-2.0 | 不能：同上，BAM 输入 | 外部可执行 |
| dupRadar | GPL-3.0（Bioconductor） | 不能：需要 BAM + GTF 计算 duplication | R 包，不装 |
| scater（Bioconductor，已装在本机 R） | BSD-3-Clause | 部分：单细胞包的 `addPerCellQC` 算文库大小/检出基因数，PCA；但面向 SingleCellExperiment、不做分组相关、样本互换、性别标志、协变量检查 | R 依赖重，且输出格式与我们不符 |
| scanpy 1.13.1（PyPI 查 2026-12-16） | BSD-3-Clause | 部分：`pp.calculate_qc_metrics` 文库大小/n_genes、PCA；单细胞为主，需要 anndata + numba 等一串新包 | 10+ 新依赖，不划算 |
| Seurat（CRAN） | MIT | 部分：单细胞 QC，R 对象，依赖重 | 不装 |
| scikit-learn 1.10.0（PyPI） | BSD-3-Clause | 部分：只提供 PCA（`sklearn.decomposition.PCA`），其余指标仍要自己算 | 已在 `.venv`（pydeseq2 传递依赖），但 numpy SVD 10 行等价 |
| 自写 `omicsflow/qc.py`（numpy/pandas/scipy 已有） | 本项目 MIT | 能满足全部要求：文库大小、检出基因、复杂度、组内 Spearman、PCA 离心、互换、性别标志、协变量 eta²、三段式判定 | 0 新依赖，约 350 行 |

**选择与理由**

- 不引入新依赖：新增 `omicsflow/qc.py`，只用已有的 numpy/pandas/scipy；PCA 用 numpy SVD 实现（不引 scikit-learn/scanpy）。
- 阈值预登记在 `docs/QC_RULES.md`（2026-12-16 先写规则再实现）：全转录组矩阵（≥ 5,000 基因）才判文库大小（失败 <1M / 警告 <5M）与复杂度（前 100 基因占比 >0.50 失败 / >0.35 警告）；检出基因比例失败 <20% / 警告 <40%；组内最小 Spearman 失败 <0.70 / 警告 <0.85；样本互换"另一组平均相关比本组高 ≥0.10"判失败（普通组间差异 0.03–0.07 不误报）；PCA 距离 >3× 中位距离仅警告；性别标志只有在样本表声明 `sex` 并列且不符时才失败；协变量解释 PC1 方差 >0.50 且高于分组仅警告。
- 接入：`omicsflow qc` 子命令；`project prepare` 阶段写出 `work/inputs/qc.json`（进入阶段指纹）；交付层复制到 `1.QC/qc.json` 并写入 readme；报告封面：失败时顶部红色警示条 + "质控结论"徽章（通过/警告/不建议交付），第 2 节给出逐样本表与阈值说明；运行清单 `qc` 字段记录 status / recommend_delivery / issues。
- 没选的为什么没选：MultiQC/Qualimap/RSeQC/dupRadar 都需要 FASTQ/BAM，计数矩阵输入下不可用；scater/scanpy/Seurat 是单细胞 QC 套件（重依赖、缺分组级规则），只为 PCA 引它们不值得。

## OP 2.3 引擎一致性对照（需求：PyDESeq2 与 R DESeq2、edgeR 在同一数据上对照，输出一致性报告；阈值预先写定）

| 候选 | 许可证 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|
| PyDESeq2 0.7.0（已在 `.venv`，默认引擎） | MIT | 是：对照的 A 方，Wald 检验输出标准列 | 已有 |
| DESeq2 1.52.0（本机 R 4.6.1 系统库，2026-12-16 查 `packageDescription`） | LGPL (>= 3) | 是：同模型的参考实现，`results()` 默认独立过滤 | 已在本机 R；只由 `Rscript` 作为独立工具调用，不并入代码、不打包 |
| edgeR 4.10.7（本机 R） | GPL (>= 2) | 是：不同方法学（TMM + QL F 检验）的第二参考 | 同上；GPL 不并入代码，只在 BORROW_LOG/THIRD_PARTY 登记 |
| limma 3.68.5 / statmod 1.5.2 / locfit 1.5.9.12（edgeR、DESeq2 的 R 依赖） | GPL (>=2) / GPL-2\|GPL-3 / GPL (>=2) | 间接：被 DESeq2/edgeR 依赖 | 随系统 R 已有，不单独调用 |
| DESeq2 独立过滤关闭（`independentFiltering=FALSE`）作为主对照 | — | 部分：能去掉过滤范围差异，但会偏离 DESeq2 默认行为，且是看到结果后才想改口径 | 事后调整口径，不采纳为主指标；主规则保持预登记默认参数 |
| R 里用 `glmGamPoi` 加速 DESeq2 | GPL-3 | 不必要：规模数据单次 24 秒，不需要 acceleration | 新装 R 包 |
| clusterProfiler / apeglm 等 R 生态包做对照 | Artistic-2.0 / GPL-3 | 不能：不做独立差异检验对照 | 不装 |
| 自写在 Python 里复算 DESeq2（禁止） | — | 不能：拿被检验对象当参考，没有独立性 | 已禁止 |

**选择与理由**

- 三个引擎都用各自默认/代表性配置：PyDESeq2 `run_differential`（Wald）；DESeq2 `DESeq()` + `results(contrast=..., alpha=...)` 默认参数；edgeR `filterByExpr → calcNormFactors → estimateDisp → glmQLFit → glmQLFTest`。R 包只作为本机独立工具由 `scripts/consistency/run_engine.R` 调用（`Rscript`），不复制代码、不作为依赖、不进发布包；缺 R 或包时给出 `E_CONSISTENCY`（退出码 3）与安装提示，不影响其它子命令。
- 阈值在实现前写定在 `docs/CONSISTENCY_RULES.md`（2026-12-16），`PAIR_RULES` 与之逐项一致；实测 FAIL 后不改阈值，也不把失败写成通过（见 `docs/BENCHMARK_CONSISTENCY.md`）。
- 没选的为什么没选：glmGamPoi 只是加速，不改变模型；关闭独立过滤属于事后调整对照口径；clusterProfiler 与差异检验无关；自写 Python 复算失去独立性。

## OP 2.4 富集扩展：GO / KEGG 离线库与版本记录（需求：GO、KEGG 的离线数据库、基因集版本记录、物种覆盖；版本写入清单）

| 候选 | 许可证 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|
| 沿用 gseapy 1.3.2 `prerank`（已在 `.venv`，PyPI 元数据 2026-12-16 查为 BSD-3-Clause） | BSD-3-Clause | 是：本地 GMT 离线富集，已接入报告与交付 | 已有 |
| MSigDB C5 GO（2023.2，human/mouse 的 CC/MF/BP；数据站直链，许可页 CC BY 4.0） | CC BY 4.0 | 是：GO 三大分支的标准符号 GMT，同时覆盖 mouse/human；CC/MF 每文件 <1 MB，BP 约 5 MB | CC/MF 入库 4 个文件共 3.34 MB；BP 不入库、`genesets fetch` 下载到 `.cache/genesets/` 并校验 sha256 |
| MSigDB 社区版 / GO 官方 go-basic.obo + GAF 自建 GMT | GO CC BY 4.0；MGI/GOA 注释文件 10–100 MB 级 | 需要自写 obo/GAF 解析并处理祖先关系，体积大 | 自建代码 + 大下载，不划算 |
| KEGG 官方 REST（`rest.kegg.jp/link/pathway`）直接下载并内置 | KEGG 受版权保护（Kanehisa Laboratories）；商业需 Pathway Solutions 许可，再分发受限 | 不能：许可不允许随仓库分发/默认商用 | 不内置、不自动下载；只保留 `--gmt` 本地钩子 |
| Enrichr 基因集库（`geneSetLibrary?mode=text`，含 GO 2023） | Enrichr 网站未给出清晰统一的数据许可（基因集来自 GO CC BY，但打包库的许可需逐项核实） | 许可不如 MSigDB 清楚，且与现有 MSigDB 来源不一致 | 不采用 |
| clusterProfiler（Bioconductor，Artistic-2.0） | Artistic-2.0 | 能做 GO/KEGG 富集，但需要 R 端运行时与 org.*.eg.db 注释包（数十 MB） | 新增 R 依赖与数据库，重 |
| fgsea（Bioconductor） | 许可页/仓库 DESCRIPTION 未核实到明确许可字段（2026-12-16 查） | 不满足"许可证清楚" | 不采用 |
| GOATOOLS 1.6.9（PyPI，BSD） | BSD | 能做 GO 富集，但需要另下 go-basic.obo + GAF（数十 MB），且富集主路径已有 gseapy | 新依赖 + 大下载，不划算 |
| blitzgsea 1.3.54（PyPI，Apache） | Apache | 只做 prerank 加速，不提供离线 GO/KEGG 库 | 新依赖，收益小 |

**选择与理由**

- 基因集仍是 MSigDB 官方数据站直链，新增 C5 GO 的 CC/MF（mouse+human 入库，各 <1 MB）与 BP（约 5 MB，不超 2 MB 入库上限：登记 URL/sha256/字节数，用 `omicsflow genesets fetch go:bp --organism mouse|human` 下载到 `.cache/genesets/` 并校验 sha256）。
- 新增 `omicsflow/genesets.py`：登记表 `genesets_registry.json` 记录每个集合的 release、sha256、字节数、基因集数、许可、来源；`omicsflow genesets list|show|fetch`；`omicsflow enrichment` 加 `--gene-set hallmark|go:cc|go:mf|go:bp`（默认 hallmark，向后兼容 `--organism`）。
- 版本写入：`enrichment.json -> gene_set`、`run_manifest.json -> gene_sets`、交付包、报告第 4 节与复现命令；阶段指纹包含 GMT sha256。
- KEGG 因许可受限不内置、不自动下载：`gene_set: kegg` 在 project.yaml 被拒绝并说明；用户可把自己有权使用的 KEGG GMT 用 `--gmt` 接入，元数据如实记为 `registered: false`。
- 没选的为什么没选：自建 obo/GAF 解析要额外代码和数十 MB 下载；KEGG REST / Enrichr 许可不清或受限；clusterProfiler/GOATOOLS 要新增重依赖与大注释库；fgsea 许可未核实；blitzgsea 不提供离线库。

## OP 2.5 已知真值验证（需求：含 spike-in 或已知差异的基准数据，召回与假阳性率达到预先写定的标准）

| 候选 | 许可证 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|
| numpy 负二项模拟 + 固定种子（脚本内自写，已在 `.venv`） | BSD-3-Clause（numpy） | 能：直接控制真值（真实 log2FC、null 基因）、重复数、离散度与文库因子；真值表可复现，无需下载 | 0 新依赖，约 150 行脚本 |
| splatter（Bioconductor，GitHub DESCRIPTION 查为 GPL-3 + file LICENSE） | GPL-3 | 能：真实 RNA-seq 模拟（负二项 + 离散度趋势） | 需 R 依赖；GPL 只可本机独立调用，且要另写参数与真值提取，不并入代码 |
| polyester（GitHub DESCRIPTION 查为 Artistic-2.0） | Artistic-2.0 | 能：RNA-seq 模拟（基于转录本丰度） | R 依赖 + 需构造转录本/注释输入，重 |
| powsimR（GitHub DESCRIPTION 未取到 License 字段，未核实） | 未核实 | 能：DE 功效模拟 | 许可证不清 + R 依赖重，不采用 |
| DSS（Bioconductor 页面未核实到明确许可证字段） | 未核实 | 能做负二项模拟与差异检验 | 许可未核实，不采用 |
| 公开 spike-in 基准（ERCC / SEQC 混合样本计数表） | 各数据仓库许可不一，本轮未核实 | 能提供实验层面的已知倍数变化，但需逐数据集核许可与下载体积 | 未用于本轮（结果文档"未验证"里如实写明） |
| nf-core/test-datasets 差异分析测试数据（SRP254919） | 仓库 MIT；底层数据许可未核实 | 不能：只有真实计数，没有已知真值表 | 已用于演示，不适合真值验证 |

**选择与理由**

- 用 numpy 固定种子按真值生成负二项计数（8,000 基因 × 12 样本，6 vs 6；800 个真 DE：strong |log2FC|=2 200 个、moderate =1 300 个、weak =0.5 300 个），另生成纯 null 数据集 B；写成 `scripts/benchmark_known_truth.py`，直接调用 `omicsflow.engine_pydeseq2.run_differential`。
- 判定标准先写进 `docs/KNOWN_TRUTH_RULES.md`（2026-12-16，早于脚本与运行）：strong 召回 ≥0.90、moderate 召回 ≥0.60、null 基因 FPR ≤0.010、FDP ≤0.080、方向一致 ≥0.95、纯 null 显著数 ≤5、纯 null p<0.05 比例 ≤0.10。
- 实测 PASS（详见 `docs/BENCHMARK_KNOWN_TRUTH.md` 与 `.json`）：strong 1.000、moderate 0.893、weak 0.437、FPR 0.0065、FDP 0.0728、方向 1.000；纯 null 拒绝 0 个、p<0.05 比例 0.0508；耗时 12.9 秒。
- 没选的为什么没选：splatter/polyester 需引入 R 模拟依赖且参数与真值提取要另写；powsimR/DSS 许可证未核实；公开 spike-in 数据许可与体积未核，本轮未用（已在未验证项注明）。

## OP 3.2 16S 下游：多样性 / PERMANOVA / 多方法差异丰度共识（需求：先核许可，多方法共识，不并入 GPL/AGPL 代码）

| 候选 | 许可证（本机 R `packageDescription` 实查 / GitHub API 2026-12-16） | 星数 / 最近更新 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| ANCOMBC 2.14.0（`ancombc2`，Bioconductor；GitHub MATRIX-Research-Lab/ANCOMBC） | Artistic-2.0（R 包字段；GitHub API license 为 None） | 145 / 2026-12-13 | 是：组成数据差异丰度，自带 BH q 值 | 已装在本机 R 4.6.1；GPL 系不适用，但仍通过 Rscript 独立调用、不并入代码 |
| Maaslin2 1.26.0（Bioconductor；GitHub biobakery/Maaslin2） | MIT + file LICENSE（R 包字段；GitHub API NOASSERTION） | 159 / 2026-02-05 | 是：CLR 线性模型 + BH，生态常用 | 已装；依赖数据表/绘图，调用时关闭绘图 |
| MicrobiomeStat 1.4（`linda`，GitHub cafferychen777/MicrobiomeStat 等镜像） | GPL-3（R 包字段） | 52（镜像）/ 2026-06-06 | 是：LinDA 线性模型差异丰度 | 已装；GPL-3 → 只做本机独立工具（`Rscript`），不并入代码、不随仓库分发 |
| ALDEx2 1.44.0（Bioconductor） | GPL (>= 3)（R 包字段） | 未单独查（Bioconductor 包） | 是：CLR + Monte-Carlo t 检验 | 已装；GPL-3 → 同上只调用 |
| vegan 2.7.6（`adonis2`/`betadisper`，GitHub vegandevs/vegan） | GPL-2.0 | 555 / 2026-12-14 | 是：PERMANOVA 与 PERMDISP 的金标准实现 | 已装；但为减少依赖，本流程用 numpy/scipy 按同一公式实现 PERMANOVA/PERMDISP，并用公式级单元测试核对（未引用 vegan；仅在验证时作为已知方法名参考） |
| phyloseq 1.56.0（Bioconductor；GitHub joey711/phyloseq） | AGPL-3（R 包字段；GitHub API license 为 None） | 654 / 2026-02-27 | 能：整合 α/β/PERMANOVA；但 AGPL-3 | 不采用：AGPL 传染性更强，且功能已在 numpy/scipy 内实现 |
| scikit-bio 0.6.x（GitHub scikit-bio/scikit-bio） | BSD-3-Clause | 1272 / 2026-12-13 | 能：α/β 多样性、PERMANOVA 在 `stats` 里 | 不采用：`.venv` 未装，新增依赖无必要；numpy/scipy 足够 |
| statsmodels（PyPI） | BSD-3-Clause（PyPI 元数据） | — | 能做 PERMANOVA 的 ANOVA 分解，但没有置换检验封装 | 不采用：未安装，增加依赖无收益 |
| 自写 numpy/scipy（PERMANOVA/PERMDISP/α/β/CLR） | 本项目 MIT | — | 是：按预登记公式实现，0 新依赖 | 约 150 行；单测用已知构造验证 |

**选择与理由**

- 四个 R 差异丰度方法（ANCOMBC 2.14.0、Maaslin2 1.26.0、MicrobiomeStat 1.4 `linda`、ALDEx2 1.44.0）各自独立运行，经 `scripts/amplicon/run_da_methods.R` + `Rscript` 调用，统一输出 `feature_id, effect, pvalue, qvalue, method`；不复制/不打包 GPL 代码。
- α 多样性（Observed/Shannon/Simpson）、β 距离（Bray-Curtis/Jaccard/Aitchison）、CLR、PERMANOVA、PERMDISP 用 numpy/scipy 自写，按 `docs/AMPLICON_RULES.md` 预登记公式，不引入 vegan/phyloseq/scikit-bio。
- 共识规则：每方法 q < 0.10；至少 2 个方法显著且方向一致才记共识阳性；单个方法失败如实记录、不用缺失方法凑数。
- 没选的为什么没选：phyloseq AGPL-3；scikit-bio/statsmodels 要新增依赖且没有不可替代的功能；vegan 虽已安装但自写公式更透明、可单独单元测试。

## OP 3.3 16S 已知真值：合成菌群模拟（需求：已知组成的模拟菌群数据集，检出与丰度偏差在预登记范围内）

| 候选 | 许可证 | 星数 / 最近更新 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| numpy 固定种子 Gamma-Poisson（负二项）自写模拟 | numpy BSD-3-Clause（已有依赖） | — | 能：直接控制真值比例、20 个强差异 feature、分组、深度、离散度与纯 null 对照 | 0 新依赖，约 120 行；真值可完全复现 |
| scikit-bio 模拟/PERMANOVA | BSD-3-Clause | 1272 / 2026-12-13 | 部分：有 PERMANOVA 与多样性，但无群落差异模拟器 | 新增依赖，不采用 |
| vegan `simulate.nullmodel` / `rrarefy` | GPL-2.0 | 555 / 2026-12-14 | 部分：能做零模型模拟，但不直接生成已知 log2FC 的差异丰度真值 | 需 R 端模拟与真值提取，另有 GPL 依赖 |
| R `compositions` / `zCompositions` | GPL（Bioconductor/CRAN，未逐项核） | — | 只做零值替换/CLR 处理，不提供真值模拟 | 未安装，不采用 |
| splatter（GEO 模拟，RNA-seq 用） | GPL-3（GitHub DESCRIPTION） | — | 不能：是转录组负二项模拟，不是 16S 群落组成 + 差异丰度真值 | 需要整条 16S 真值映射，重 |
| Qiime2 / QIIME2 模拟 | BSD-3（QIIME2 仓库） | — | 不能：需要 QIIME2 环境（未装）且不提供预登记共识指标 | 重环境 |
| 公开 16S 已知组成 mock 数据（e.g., ZymoBIOMICS 已发表 mock） | 数据许可未核实（本轮未下载） | — | 可作为真实实验补充，但非本轮必需且许可/下载未核 | 本轮未用，列为未验证项 |

**选择与理由**

- 按 `docs/AMPLICON_RULES.md` §5 预登记设计自写模拟（60 taxa、16 样本、10 up + 10 down 强差异 log2FC ±1.5、40 null、dispersion 0.05、深度 LogNormal(log5000, 0.3)、seed 20261218/20261219），`scripts/benchmark_amplicon.py` 调 `run_amplicon` 全流程（4 个 R 方法共识）。
- 实测 PASS（10.5 秒，详见 `docs/BENCHMARK_AMPLICON.md`）：PERMANOVA p=0.001、R²=0.4573；相对丰度 Spearman 均值 0.971、log2 偏差中位数 0.2364；强差异召回 1.000、方向 1.000、不变 feature FPR 0.05（阈值边界 2/40）、共识 FDP 0.0909；纯 null 共识阳性 0 个。
- 没选的为什么没选：scikit-bio/vegan 无现成“已知真值差异组成”模拟，需另写且引入依赖；splatter 是 RNA-seq 模拟不是 16S；公开 mock 许可未核本轮未用（已写入未验证项）。

## OP 3.4 低生物量与污染警示（需求：阴性对照缺失时给出明确警示，不下强结论；警示文本经作者审阅）

| 候选 | 许可证 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|
| 自写 `assess_warnings`（基于样本表 `control_type/sample_type/is_negative_control/group` 识别对照 + 总读数阈值 + 对照相对丰度比值） | 本项目 MIT | 是：无新依赖，文案预登记在 `docs/AMPLICON_RULES.md` §4 | 约 60 行 |
| phyloseq + decontam（Bioconductor） | phyloseq AGPL-3；decontam Artistic-2.0（安装需另装） | 能：用阴性对照做污染概率评估 | decontam 本机未装；AGPL 依赖；规则要求“提示与明确警示、不下强结论”，不需要复杂模型 |
| microDecon | GPL-3（R 包） | 能：基于对照去污染 | 未安装，GPL；且去污染会改动原始计数，超出“警示”范围 |
| QIIME2 `q2-deblur`/`filter-stats` | BSD-3 | 部分：流程层过滤/评估，本机无 QIIME2 | 重环境，不采用 |
| `scikit-bio` 自带统计 | BSD-3 | 不能：无对照污染警示 | 不适用 |
| 自写规则以外的外部服务/数据库（如 source tracking 数据库） | 许可不一 | 不能：需要外部参考库且不下强结论 | 不采用 |

**选择与理由**

- 预登记文案（`W_NO_NEGATIVE_CONTROL` / `W_LOW_BIOMASS` / `W_CONTAMINATION_SUSPECTED`）写在 `docs/AMPLICON_RULES.md` 第 4 节，代码与报告、JSON 共享同一文本；无阴性对照时只输出 `W_NO_NEGATIVE_CONTROL`，代码与测试都不输出“未发现污染”。
- 当前状态：文案尚未经作者审阅（任务清单 3.4 的验收项）；需作者确认后再改文案并打勾。
- 没选的为什么没选：decontam 要新增 R 包且规则只需警示；microDecon 会改计数超出范围；phyloseq AGPL；QIIME2 环境重。

**波次 3 收尾补充（2026-12-16）**：`vegan` 2.7.6（GPL-2.0，本机 R 4.6.1，GitHub vegandevs/vegan 555 星 / 2026-12-14）不并入代码，只通过 `scripts/amplicon/vegan_reference.R` 独立调用 `adonis2` 与 `betadisper` 做 PERMANOVA/PERMDISP 数值对照；对照容差（F 相对误差 ≤1e-4、R² 绝对误差 ≤1e-4、p 绝对差 ≤0.10）写在对照脚本与运行前说明中；实测 PASS（见 `docs/BENCHMARK_AMPLICON_VEGAN.md`）。


## OP 4.1 代谢组定量表接入、缺失处理、QC 与归一化（需求：定量表接入、缺失/归一化、QC CV 与进样顺序漂移）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 自写 numpy/pandas/scipy（过滤、KNN/中位数插补、PQN、log2、QC CV 与 Spearman 漂移） | 本项目 MIT；numpy/pandas/scipy 为 BSD-3-Clause（已有依赖） | — | 能：按 `docs/METABOLOMICS_RULES.md` 预登记规则实现，0 新依赖 | 约 250 行；可完全单测 |
| R `impute` 1.86.0（Bioconductor，本机已装） | GPL-2（R 包字段实查） | Bioconductor | 能：`impute.knn` 做 KNN 插补 | 已装；只通过 `scripts/metabolomics/reference_check.R` 本机 Rscript 调用做 RMSE 对照，不并入代码；其近邻方向是 feature，与自写样本近邻不同 |
| R `pcaMethods` | 未查（本机未安装） | Bioconductor | 能：KNN/PPCA 插补与 PQN | 未安装；不采用 |
| `scikit-learn` 1.10.0（本机 `.venv`） | BSD-3-Clause | — | 部分：`KNNImputer` 存在但需额外转换且会引入新调用面 | 已有依赖（PLS-DA 用），不用于插补 |
| `statsmodels` | BSD-3-Clause | — | 能：OLS 与多重检验，但未装 | 未安装；无必要 |
| `pandas` 3.1.2 / `numpy` 2.5.5 / `scipy` 1.18.1 | BSD-3-Clause | — | 是：表格读写、数值与 Spearman 检验 | 已安装 |

**选择与理由**

- 按预登记规则用 numpy/pandas/scipy 自写过滤、插补、PQN 与 QC；R `impute::impute.knn` 只作为独立参考工具在基准脚本中调用并记录 RMSE（自写 0.3744 vs R 0.3105，比值 1.206 ≤1.25）；PQN 因子与 R 独立手算最大相对差 4.95e-7。
- 没选的为什么没选：pcaMethods/statsmodels 未安装且会增加依赖；scikit-learn KNNImputer 不提供按样本距离加权 1/(d+1e-6) 的现成行为，自写更透明可测。

## OP 4.2 代谢组线性模型家族、比值家族与 PLS-DA 防泄漏（需求：预登记、家族内 FDR、防泄漏交叉验证、与已知结果回归）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 自写 numpy/scipy OLS + BH（线性与比值家族） | 本项目 MIT；numpy/scipy BSD-3-Clause | — | 能：按预登记公式 OLS `y~1+group+covariates` 双侧 t、家族内 BH、共线报 `E_META_DESIGN` | 约 160 行；0 新依赖 |
| R 基础 `lm`（R 4.6.1 本机） | R 本体 GPL-2 | — | 能：OLS 参考实现 | 通过 `scripts/metabolomics/reference_check.R` 独立调用核对 p 与 log2FC（最大差 4.98e-14），不并入 |
| R `limma` 3.68.5（本机已装） | GPL (>= 2)（R 包字段实查） | Bioconductor | 能：经验贝叶斯检验（与预登记普通 OLS 不同） | 已装；未采用，因规则预登记的是普通 OLS 双侧 t；GPL 不并入 |
| R `mixOmics` 6.36.0（本机已装） | GPL (>= 2)（R 包字段实查） | Bioconductor | 能：PLS-DA / sPLS-DA | 已装；未采用：GPL，且其 CV 结果与预登记外层/内层防泄漏流程不易逐步核对 |
| `scikit-learn` 1.10.0（`PLSRegression` / `StandardScaler` / `StratifiedKFold`） | BSD-3-Clause（本机元数据） | — | 是：按预登记外层 5 折×3 次、训练折内标准化与 top_k 筛选、内层 3 折选成分 | 已有依赖；实测混合 CV 1.000、纯 null CV 0.506 |
| R `ropls` | 未查（本机未安装） | Bioconductor | 能：OPLS-DA/PLS-DA | 未安装；不采用 |
| `statsmodels` | BSD-3-Clause | — | 能：OLS，但未装 | 不采用 |

**选择与理由**

- 自写 OLS 与 R `lm` 数值一致（p 最大绝对差 4.98e-14），BH 家族内校正有公式级单测；PLS-DA 用 scikit-learn 且所有特征筛选/标准化在训练折内完成，纯 null 数据 CV 平衡准确率 0.506，未见标签泄漏。
- 未验证：与作者论文“207 项中 72 项”回归——无公开数字、不读真实数据，由 Claude 本机执行（任务清单 4.2 标 [~]）。
- 没选的为什么没选：limma 的经验贝叶斯检验超出预登记范围；mixOmics GPL 且流程封装不透明；ropls 未装未核许可；statsmodels 未装。

## OP 4.3 代谢组通路富集与可视化（需求：通路富集、PCA/火山/QC CV/通路图，图数值可核对）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 自写 `scipy.stats.hypergeom` 超几何 + BH，通路表由用户 `--pathways` 提供 | scipy BSD-3-Clause；本项目 MIT | — | 是：按预登记机制不内置通路库，用户自带 `feature_id,pathway_id,pathway_name` | 约 50 行；0 新依赖、0 数据许可风险 |
| `matplotlib` 3.11.2（本机 `.venv`） | matplotlib 许可（PSF 风格） | — | 是：PCA/火山/QC CV/通路条形图；每图数据写入 `figures/data/*.tsv` | 已有依赖 |
| `gseapy` 1.3.2 | BSD-3-Clause | — | 能做 ORA/GSEA，但需 GMT 基因集，代谢物 ID 不对口且本轮规则只要求超几何 | 已有依赖；未用 |
| R `clusterProfiler` | Artistic-2.0 | — | 能：富集分析，但需要 R 与物种注释库，本机未装 | 未安装；不采用 |
| MSigDB C5 GO / Hallmark（已入库为 RNA-seq 基因集） | CC BY 4.0 | — | 不能直接用于代谢物通路（基因符号而非代谢物 ID） | 已有数据；不用于代谢组 |
| KEGG PATHWAY | 受版权保护，商业使用需 Pathway Solutions 许可 | — | 不能内置：许可受限 | 不内置，见 `docs/THIRD_PARTY.md` |

**选择与理由**

- 按预登记规则只做超几何检验 + BH，通路库由用户提供（避免 KEGG/商用库许可风险）；图形全部由 matplotlib 生成并同步输出 `figures/data/{pca_scores,volcano_data,qc_cv_top,pathway_data}.tsv`，端到端测试断言 `volcano_data.tsv` 的 log2FC/p 与 `differential_linear.tsv` 逐值一致。
- 没选的为什么没选：gseapy 面向基因 GMT 且不是本轮预登记的 ORA 公式；clusterProfiler 未装；MSigDB 是基因集不对口；KEGG 许可受限不内置。


## OP 5.1 客户级中英双语报告与方法学自动成文（需求：双语、方法学含软件版本、QC 摘要、结论只写证据支持）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 现有 Jinja2 模板扩展（`omicsflow/templates/report.html.j2` + 新增 `report_en.html.j2`） | Jinja2 BSD-3-Clause（已有依赖，本机 3.1.6） | — | 能：单文件静态 HTML、图片 base64、中英两份、自动生成方法学段落与证据支持摘要 | 0 新依赖；复用 `report.py` 上下文 |
| Quarto / R Markdown / Pandoc | 许可未核实（本机未安装） | — | 能：多格式出版级报告 | 新增外部二进制与依赖；与单文件离线 HTML 目标不符 |
| WeasyPrint（HTML→PDF） | BSD-3-Clause（PyPI 元数据，未安装） | — | 部分：只需 PDF 时有用，本轮要求单文件 HTML | 未安装；新增依赖 |
| MkDocs Material | MIT（未安装） | — | 不能直接满足：依赖站点构建流程，非单文件报告 | 不采用 |
| docx 模板（python-docx） | MIT（未安装） | — | 能：Word 交付，但图片/样式与现有 HTML 流程重复 | 未安装；不采用 |

**选择与理由**：扩展现有 Jinja2 报告，新增完整英文模板与 `--lang zh|en|both`，方法学段落由 `build_context` 从同一上下文自动生成（避免手写数字），摘要只复述计算结果。验收“作者逐页审”需作者完成（任务清单 5.1 标 `[~]`）。

## OP 5.2 商务模板：接收清单、范围声明、交付清单、变更与重跑记录（需求：模板齐全）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 自写 Markdown 模板（`omicsflow/commercial.py` + `docs/templates/`） | 本项目 MIT | — | 是：5 份模板，清单可对真实交付包算 sha256，变更表可填条目 | 0 新依赖 |
| python-docx | MIT（未安装） | — | 部分：生成 Word 表单，但模板已可用 Markdown 签收与打印 | 未安装；不采用 |
| pandoc 模板 | 许可未核实（未安装） | — | 能：Markdown→docx/pdf | 额外外部依赖；不采用 |
| CookieCutter | BSD-3-Clause（未安装） | — | 不适用：面向项目脚手架，不是商务表单 | 不采用 |
| LaTeX 合同模板 | LPPL/许可复杂 | — | 过重且法务条款仍需作者确认 | 不采用 |

**选择与理由**：用纯 Markdown 模板与 CLI `omicsflow templates --kind ... --out`，其中 `manifest` 可读取交付包真实文件与 sha256；`tests/test_commercial.py` 覆盖 5 份模板内容与 CLI。

## OP 5.3 工时与报价估算工具（需求：按样本数、分析类型、复杂度，说明假设、可调）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 自写 Python 估算器（`omicsflow/commercial.py` / `quote.py`） | 本项目 MIT | — | 是：基础费 + 每样本费、复杂度系数、额外专家工时、自定义费率 JSON、假设清单 | 0 新依赖；约 120 行 |
| 表格软件公式（Excel/飞书表格） | — | — | 能：人工调参，但不能进 CLI/测试，规则难以版本化 | 需人工维护；不采用 |
| `openpyxl` 导出 Excel | MIT（未安装） | — | 部分：只是输出格式 | 未安装；不采用 |
| 商业报价 SaaS | 专有/订阅 | — | 不适用：需联网与账号，违背离线原则 | 不采用 |
| `decimal` 标准库（替代浮点） | PSF | — | 能：更精确金额，但当前 2 位小数足够且单测覆盖 | 未采用 |

**选择与理由**：透明公式 + JSON 输出，默认费率明确标注为示例且可通过 `--rates-json` / `--hour-rate` 覆盖；假设列入输出与测试。

## OP 5.4 本地处理、不联网自检与数据销毁记录（需求：断网运行验证）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 自写 `sitecustomize.py` 注入 + 拦截 socket（`omicsflow/security.py`） | Python PSF；本项目 MIT | — | 是：无需 root，子进程树 Python 层拦截 `connect/connect_ex/create_connection/getaddrinfo` 后跑完整 demo | 0 新依赖；约 90 行 |
| Linux `unshare -n` 网络命名空间 | util-linux GPL-2（本机 macOS 无） | — | 能：系统级断网验证 | 仅 Linux 且需权限；不适用本机 |
| macOS `sandbox-exec` | 系统自带（已弃用，行为受限） | — | 部分：受 sandbox profile 限制 | 未采用，避免依赖弃用接口 |
| 系统防火墙关闭网络 | 系统设置 | — | 能：最真实，但会中断用户其它网络 | 高风险，不自动执行 |
| mitmproxy / tcpdump 抓包审计 | MIT / BSD（未安装 tcpdump 需权限） | — | 部分：可审计是否联网 | 需权限与额外工具；不采用 |
| 静态 AST 扫描 import | Python 标准库 `ast` | — | 是：发现网络相关导入（白名单 `genesets.py` 显式 fetch） | 已实现 |

**选择与理由**：用 socket 层拦截跑完整 demo 实测 PASS（`docs/OFFLINE_CHECK.md`、`docs/offline_check.json`），并如实写明“不是系统防火墙、不拦截外部二进制”。数据销毁记录模板已随 `templates` 写出。

## OP 5.5 免责声明与已验证范围说明（需求：只写验证过的，经作者确认）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 自写 `docs/DISCLAIMER.md`（中英，逐条对应证据文件） | 本项目 MIT | — | 是：已验证/未验证/不纳入范围分表列明，披露 OP 2.3 FAIL 等未通过项 | 0 依赖 |
| 通用法律免责声明模板（在线/模板站） | 来源许可不明 | — | 不能直接套用：不是本项目真实能力，且法务条款 AI 不替代 | 不采用 |
| 许可证扫描器（如 reuse / scanCode） | 未核实（未安装） | — | 部分：可辅助许可审计（留待波次 6.6） | 未安装；本轮不采用 |
| 在报告内嵌法律条款 | — | — | 不能：需作者与客户确认，报告只放范围提示 | 未采用，报告仅提示并指向本文件 |
| 商业条款由作者另拟 | — | — | 是：最终条款作者确认，AI 不替代法务 | 已写入限制 |

**选择与理由**：`docs/DISCLAIMER.md` 只列有实测证据的已验证范围，明确未验证项（引擎一致性 FAIL、Docker 上游未跑、论文数字回归未做等）；报告模板也嵌入免责声明。验收“经作者确认”尚未完成（任务清单 5.5 标 `[~]`）。

## OP 6.1 回归基准库：每种分析固定输入+期望值进入 CI（需求：防数值漂移）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 自写合成夹具 + JSON 期望值（`scripts/make_golden.py`、`tests/fixtures/golden/`、`tests/test_golden.py`） | 本项目 MIT；使用已装 PyDESeq2/gseapy/numpy/pandas/scipy | — | 是：转录组/富集/扩增子/代谢组各 1 套，固定种子，约 1.9 秒 | 夹具约 30 KB；0 新依赖 |
| pytest-regressions / syrupy 快照 | MIT / Apache-2.0（未装） | — | 能：快照对比，但需要新增 pytest 依赖且现有测试用 unittest | 不采用，避免换测试框架 |
| DVC 数据版本控制 | Apache-2.0（未装） | — | 过重：本需求只需小夹具随 git 入库 | 不采用 |
| nf-test | MIT（未装，依赖 Nextflow/Docker） | — | 不适用：只测 nf-core 流程且受 G2 阻止 | 不采用 |
| Great Expectations / pandera 数据契约 | Apache-2.0 / MIT（未装） | — | 部分：适合表结构校验，不替代分析数值回归 | 不采用 |
| 已有已知真值基准脚本直接挂 CI | 本项目 MIT | — | 部分：耗时较长（16S 含 R）；Golden 夹具更快更稳 | 保留基准脚本，另建轻量 Golden |

**选择与理由**：固定合成输入 + 期望 JSON 最轻、无新依赖，覆盖四类分析且每类断言毒性与关键标签集合；CI 增加显式 step，`unittest discover` 也会执行。局限：富集/扩增子/代谢组容差已写明，重新生成需审 diff。

## OP 6.2 错误注入与模糊测试输入解析（需求：无崩溃、无静默错误）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 自写载荷 + 固定种子变异测试（`tests/test_fuzz.py`） | 本项目 MIT；Python 标准库 | — | 是：15 种畸形载荷 + 40 轮变异，覆盖 9 个解析器，0.1 秒 | 0 新依赖 |
| Hypothesis 属性模糊测试 | MPL-2.0（未装） | — | 能：自动生成输入；但需新依赖且可能拖慢测试 | 不采用 |
| Atheris（Python 覆盖率引导模糊器） | Apache-2.0（未装） | — | 能：更强覆盖；需额外安装与持续语料 | 不采用 |
| 系统 `fuzz`/`radamsa` | GPL/许可未核实（未装） | — | 外部二进制，不便进跨平台 CI | 不采用 |
| pandera/Pydantic schema 校验全覆盖 | MIT/Apache-2.0（pandera 未装；pydantic 已装） | — | 部分：可做表 schema，但本轮要求解析层不崩溃而非重写读表 | 未引入 pandera |
| 仅依赖 pytest.raises 参数化 | MIT（未装 pytest） | — | 现有 unittest 已可参数化 | 不采用 |

**选择与理由**：测试直接驱动真实解析函数，并发现并修复了 7 类缺口（异常未包装、重复表头静默改名、负数/NaN/inf/文本数字、YAML 结构、JSON、空 GMT、样本/分组空值），详见 `docs/FUZZ_TESTING.md`。未覆盖 CLI 全参组合与 HTML 输入。

## OP 6.3 独立统计审查材料（需求：≤1 万字、不含真实数据、可交另一模型审）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 自写 `docs/STATISTICAL_REVIEW.md`（3,886 字符） | 本项目 MIT | — | 是：方法与预登记、已知真值设计、风险清单、期望输出格式 | 0 依赖；不含原始数据 |
| 调用外部模型（Codex/GPT）自动审 | 专有服务/需账号与网络 | — | 当前环境无外部模型通道且可能涉及数据出境 | 未执行，留作者送审 |
| 直接把基准 JSON 全文附上 | 本项目 MIT | — | 会超出篇幅且含大量数值细节；审查材料只列设计摘要 | 未采用 |
| 生成 PDF/DOCX 版本 | 需新增转换工具 | — | 非必需，Markdown 便于模型/专家阅读 | 未采用 |
| 法务/统计顾问人工审查 | — | — | 最终更权威，但本轮可先备材料 | 作者可另行安排 |

**选择与理由**：材料控制在 1 万字内并明确列出已知风险（共识未跨方法校正、PLS-DA 小样本、α=0.1 偏宽、MNAR 插补、基准自证循环、人工确认清单）。任务清单 6.3 标 `[~]` 需作者交给外部模型/专家审阅并回填意见。

## OP 6.4 性能与内存预算、规模测试记录（需求：报告实测数字，不估算）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 汇总现有基准实测写 `docs/PERFORMANCE_BUDGET.md` | 本项目 MIT | — | 是：列出 demo/全基因/代谢组/扩增子/离线/报告渲染实测与预算余量、未测项 | 0 依赖 |
| 重跑全基因规模并记录峰值 RSS | 数据许可未核实、不入库；本机已有 `.cache/o19` | — | 可复核，但重跑需数据缓存与数分钟；已有 2 遍实测+协变量实测 | 不在本轮重复 |
| `py-spy` / `memory_profiler` 剖析 | MIT / BSD（未装） | — | 能：细粒度热点，但当前预算已由墙钟与 `/usr/bin/time -l` 覆盖 | 未装；不采用 |
| `pytest-benchmark` | BSD-2（未装） | — | 能做微基准，但会引入依赖且 CI 机器波动大 | 不采用 |
| Linux cgroup / Docker stats | — | — | 容器内更准，但 Docker 受 G2 暂停 | 未用 |

**选择与理由**：只用已记录实测值，预算目标与余量分开，未测项单列；发现并保留历史 O(n²) 修复（claims pack 55.26s→0.96s）。

## OP 6.5 包装与干净克隆验收（需求：README/示例报告/清单完整，干净克隆可跑）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| `git clone` 仓库到 `.cache/clean_clone_wave6` + 新建 venv 安装 + 跑门禁/全测/demo | 本项目 MIT；依赖许可见 `docs/LICENCE_AUDIT.md` | — | 是：复用 `requirements.lock` / `bootstrap.sh` 流程 | 需要本地已装包缓存或联网安装 |
| `pip wheel .` 检查构建产物含模板 | setuptools（MIT） | — | 部分：能发现模板漏打包，但干净克隆验收仍是最终标准 | 轻量，采用为补充 |
| Docker 干净镜像验收 | Docker 受 G2 暂停 | — | 不适用 | 不采用 |
| `uv pip install --require-hashes` | uv（Apache-2.0/MIT 双许可） | — | 能：按锁安装；干净克隆可用 | 若 uv 不可用则用系统 python venv |
| 只检查 `git status` 干净 | git GPL-2（工具，不并入） | — | 不能证明可安装可运行 | 不充分 |

**选择与理由**：README 中英文已补 0.2.0 命令、商业级文档索引、CI 与演示数据许可警示；干净克隆实际在新 venv 安装并运行 precommit、全测、demo 作为最终验收，结果写入 `PROGRESS.md`。

## OP 6.6 商业许可审计（需求：矩阵完整、无许可不明项进入默认流程）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 自写 `docs/LICENCE_AUDIT.md` + 更新 `docs/THIRD_PARTY.md` | 本项目 MIT | — | 是：55 个 Python 包、9 个 R 包、数据与镜像逐项矩阵；补 pydantic/numpy/scipy/pandas | 0 新依赖 |
| `pip-licenses` / `reuse` / `ScanCode` 自动扫描 | MIT / GPL-3.0 / Apache-2.0（均未装） | — | 能：辅助提取许可证；但无法判断商业边界与数据许可，且需新增工具 | 未装；用 `importlib.metadata` 实查替代 |
| 直接依赖 `pip-audit` | Apache-2.0（未装） | — | 部分：查漏洞而非许可矩阵 | 不采用 |
| 法务人工审查 | — | — | 最终需作者/法务确认；本轮先出工程矩阵 | 作者确认项 |
| 清理 SRP254919 演示数据 | — | — | 直接移除会破坏 demo/既有截图与测试；本轮已在矩阵标为未核实且非商业素材 | 未改动，替代方案已写明 |

**选择与理由**：55 个 Python 发行包全部为宽松/MPL（无 GPL/AGPL/不明）；GPL 系 R 包只本机独立调用不随仓库分发；MSigDB CC BY 4.0 可用，KEGG 拒绝内置；SRP254919 与 nf-core 测试数据许可未核实，明确不进入正式商业交付输入，给出客户数据/合成夹具替代；Docker 镜像逐镜像审计留待 G2 后。

## OP 6.7 软件署名与商业化边界说明（需求：文档经作者审阅，法律条款作者确认）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 自写 `docs/COMMERCIAL_BOUNDARY.md` | 本项目 MIT | — | 是：谁拥有什么、MIT 核心 vs 收费服务、不做清单、保密、责任限制、待法务确认项 | 0 依赖 |
| 直接套用网上的软件服务合同模板 | 来源许可不明 | — | 不能：非本项目事实且需法务 | 不采用 |
| 在报告内嵌商务条款 | — | — | 不适用：与免责声明冲突且难维护 | 报告只指向独立文档 |
| 法务起草正式合同 | — | — | 后续由作者/法务完成 | 不在本轮范围 |
| 把报价费率写入公开仓库 | — | — | 可能泄露商业定价；模板保持占位与可配置 | 不采用 |

**选择与理由**：明确 MIT 代码免费、收费在服务；列清客户数据归属、第三方许可边界与责任限制建议；免责声明已引用该文件，现文件已创建。验收“经作者审阅”尚未完成，任务清单 6.7 标 `[~]`。



| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 自写 `omicsflow/gate.py` + `datasets/gate_registry.json` | 本项目 MIT | —（仓库内实现） | 是：一命令登记→校验→QC→分析→交付→报告→crosscheck→参考→复现 | 0 新依赖 |
| `agent-crosscheck`（本地 sibling `edae45f`） | MIT（仓库 LICENSE 实查） | 未联网查星；本地 commit `edae45f`；旧 vendor `e1e451b` | 是：claims 0.1/0.2、结构化字段核对、PARTIAL/NEEDS_REVIEW 判定；只调用不并入仓库 | 0 新依赖，subprocess 调用 |
| `DESeq2` / `edgeR`（R 已装） | LGPL-2.1+ / GPL-2（R 包自带 DESCRIPTION 实查） | CRAN 2.7.6 系列已装，未联网查星/更新 | 是：RNA-seq 差异参考实现，复用既有 `scripts/consistency/run_engine.R` | 已装，仅本机调用 |
| `vegan`（R 已装） | GPL-2（CRAN DESCRIPTION 实查） | 本机 2.7-6，未联网查星 | 是：16S PERMANOVA `adonis2`/`betadisper` 参考，复用 `scripts/amplicon/vegan_reference.R` | 已装，仅本机调用 |
| `microbiome` 包 `dietswap` 数据（R 已装） | 包 BSD-2；数据来源 O'Keefe et al. 2015 Nat Commun, doi:10.1038/ncomms7342，Dryad `doi:10.5061/dryad.1mn1n` | 本机 1.34.0；未联网查更新 | 是：16S 公开示例，130 taxa × 222 samples，已有探针实测 | 本机已装，不分发包数据 |
| `mixOmics` 包 `nutrimouse` 数据（R 已装） | 包 GPL>=2；数据文档 Martin et al. 2007 Hepatology | 本机 6.36.0；未联网查更新 | 是：代谢组公开示例，40 samples × 21 lipids | 本机已装，不分发包数据 |
| Bioconductor `airway` 包 | 数据包许可待核实 | — | 当前本机未装且需下载约 10 MB | **待批准下载**，本轮不下载 |
| 公开代谢组 MetaboLights 条目 | 未选定/未核实 | — | 需下载，未选具体条目 | **待批准下载**，本轮不下载 |


## T7-A 单细胞引擎（scrna，2026-12-17）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| `scanpy` + `anndata` + `scikit-learn` | BSD-3-Clause | PyPI 1.11.5（2025 系列）；GitHub 星数未逐项联网核实 | 是：读 10x mtx/h5/h5ad、QC（`calculate_qc_metrics`）、HVG、PCA、kNN、UMAP/t-SNE、Leiden、Wilcoxon marker、score_genes、PAGA/DPT | 装于独立 `.venv-sc`（Python 3.12），依赖 numba/pandas/scipy 等；不改 `.venv` |
| `scrublet` | MIT | PyPI 0.3.3 | 是：双细胞评分与预测 | 轻量，依赖 scanpy/scikit-learn |
| `harmonypy` | MIT | PyPI 0.0.10 | 是：多样本 Harmony 整合，CPU 足够 | 轻量 |
| `scvi-tools` | BSD-3-Clause | PyPI 最新 | 可选：scVI 第二对照；CPU 训练较慢，本轮可以只用 Harmony，报告声明 | 依赖 torch，体积大，未默认安装 |
| `celltypist` | MIT（预训练模型许可需另核） | PyPI 最新 | 可做参考注释，但模型文件需单独下载且许可需核实；本轮先用 marker 打分 + SingleR/public 参考，报告写明 | 模型约 50–100 MB，未默认安装 |
| `decoupler` / `pertpy`(scCODA) | BSD-3-Clause | 未装 | 可做细胞通讯/比例检验；样本数足够时可选 | 依赖重，本轮按可用性决定 |
| R `SingleCellExperiment` + `scran` + `scater` + `scDblFinder` | Bioconductor 各自许可（GPL-2/3） | 本机 R 4.6.1 已装：1.34.0 / 1.40.0 / 1.40.2 / 1.26.9 | 是：独立 R 引擎参考（HVG、聚类、marker）、scDblFinder 双细胞对照；仅本机独立调用，不并入 MIT 仓库 | 已装 |
| R `splatter` | GPL-3 | 本机 1.36.0 | 是：生成已知细胞群/差异基因/批次模拟数据；独立调用，脚本入库不放代码 | 已装 |
| R `SingleR` + `celldex` | GPL-3 / 未装 | SingleR 2.14.2 已装；celldex 未装 | 参考注释备选；若 celldex 不可用不阻塞，改 marker 打分 + 公开参考表并如实写明 | celldex 需下载参考数据 |
| R `Seurat` | MIT（CRAN 许可实查 MIT） | 首次后台安装失败，未装 | 可做 R 对照与 Seurat v3 HVG；可用 SCE+scran 替代，不阻塞 | 未装 |
| R `muscat` | GPL-3 | 本机 1.26.0 | 可做 pseudobulk 聚合/差异；已有 PyDESeq2/edgeR 也可，脚本可直接聚合后调用 R DESeq2/edgeR | 已装 |

**选择与理由**：主引擎 scanpy + anndata + scrublet + harmonypy（全部宽松许可，CPU 可跑，覆盖 ≥20 图与主流流程）；R 对照用已装的 SingleCellExperiment/scran/scater/scDblFinder/SingleR（仅本机调用）；模拟用已装 splatter。`scvi-tools`/`celltypist`/`decoupler`/`pertpy` 作为可选增强，不在缺省路径强依赖；若安装失败在报告与 PROGRESS 如实标未验证。

## T7-B 空间转录组引擎（spatial，2026-12-17）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| `squidpy` + `scanpy` + `anndata` | BSD-3-Clause | PyPI 1.6.5（与 scanpy 1.11.5 兼容） | 是：Visium 读取教程能力、空间邻接图、Moran's I/Geary's C、nhood_enrichment、co_occurrence、ligrec、空间绘图 | 共用 `.venv-sc` |
| `spatialdata` | BSD-3-Clause | 未默认装 | 可选：新版 SpatialData 对象；本轮支持 Visium outs/h5ad 即可，不强制 | 依赖较大 |
| R `BayesSpace` + `SpatialExperiment` + `scran` | GPL-3 / GPL-2/3（Bioconductor 实查许可见 DESCRIPTION） | 本机 R 4.6.1：BayesSpace 1.22.0、SpatialExperiment 1.22.0、scran 1.40.0 | 是：空间域聚类参考实现；仅本机独立调用，不并入仓库 | 已装；全量 MCMC 耗时较长，gate 中记录实际耗时并可按需缩减迭代（写明） |
| R `SRTsim` | 许可证待核实（CRAN/Bioc 实查后登记） | 未装 | 可做空间模拟；若装不上或超时，改用脚本化 Python 空间模拟并如实写明 | 未定，不阻塞 |
| `cell2location` | Apache-2.0（需核实） | 未装 | 需单细胞参考且训练重；本轮 `--reference` 为空则不做去卷积并写明，不伪造 | 依赖 torch/scvi，体积大 |
| R `RCTD` / `spacexr` | GPL-3（需核实） | 未装 | 需参考单细胞数据；本轮无参考不做 | 未装 |
| Python 自写空间平滑聚类 + 模拟生成器 | 本项目 MIT | — | 作为 BayesSpace 之外的轻量主流程与模拟数据来源（已知空间域/SVG、固定 seed），并明确标注非原创替代成熟方法的理由 | 0 新依赖；复用 scanpy/squidpy |

**选择与理由**：Python 主流程用 squidpy + scanpy 处理 Visium、Moran's I、邻域/共现、ligrec 与图层；R BayesSpace 用已装版本作独立参考（仅独立进程调用）；模拟优先尝试 SRTsim，若不可用则自写可复现空间模拟（带固定真值），在 gate 报告明确说明；去卷积无参考不做并写明。

## T7-C Web 工作台（2026-12-17）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| `FastAPI` + `uvicorn` | MIT / BSD-3-Clause | PyPI 0.118.3 / 0.37.0 | 是：薄后端、静态文件、SSE/WebSocket、子进程任务队列 | 装于 `.venv-sc`；仅调用既有 CLI |
| `Vite` + 原生 TypeScript（或 Preact） | MIT | 未在仓库预装；用 npm 安装 | 是：轻量静态前端，无 Streamlit/Gradio 同质化 | 需要 node v22 已在本机；node_modules 不入库 |
| `Plotly.js` | MIT | CDN/本地打包 | 是：交互散点图（UMAP/空间图），>5 万点用 `scattergl`；自包含 HTML | 前端包约数 MB；只在结果页使用 |
| `Vitessce` | MIT | 未装 | 可选嵌入选评估；本轮不强制，避免增加前端体积 | 未采用 |
| `Streamlit` / `Gradio` | Apache-2.0 / MIT | 未装 | 能快速搭页但视觉同质化、被作者明确排除 | 不采用 |
| 现有 `omicsflow/serve.py` 标准库只读 API | 本项目 MIT | — | 保留 `/health` 等只读端点兼容；新工作台另增可写本机 API，不破坏旧行为 | 0 依赖 |

**选择与理由**：FastAPI 薄封装既有 CLI（子进程 + 任务队列 + SSE 日志），前端 Vite + TS + Plotly.js；保留旧只读 serve 行为与测试；数据全程本机 127.0.0.1；如 npm/Playwright 安装受限，如实记录未验证项。

## T7-D 交付层级与第二档模块（2026-12-17）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 现有 `omicsflow/deliver.py` + `scripts/figures/make_figures.R` 扩展 | 本项目 MIT | — | 是：复用编号目录、readme、result_tree、MD5 与 16S R 图件；新增统一 `delivery.py` 骨架与兼容别名 | 0 新依赖 |
| 16S 第二档：`vegan`（anosim/MRPP/NMDS/UPGMA）、`lefse`/自写 LEfSe 近似、`randomForest` | GPL-2 / 各自许可（本机已装 vegan 等） | 本机已装 vegan；LEfSe 许可待核 | anosim/MRPP/NMDS/UPGMA 用 vegan；LEfSe 若无可再分发实现则用已装 R 包或标注未做；随机森林用 R randomForest（GPL）独立调用 | 仅独立调用 |
| RNA-seq GO 点图 | 本项目 matplotlib（PSF/BSD 兼容） | — | 是：复用现有 GO GSEA 结果绘制点图；KEGG 不内置 | 0 新依赖 |
| 代谢组相关性与差异箱线 | 本项目 matplotlib/seaborn（BSD） | — | 是：复用现有结果表 | 0 新依赖 |
| `northstar`/诺禾模板文字 | 无公开许可/商业模板 | — | 不复制其受版权保护内容；仅按公开的编号模块命名惯例重排 | 不采用 |
| 符号链接兼容旧路径 | OS 功能 | — | 是：旧 `0.SupFile/6.Report` 等在 delivery.json 映射，必要时 symlink；不破坏既有 gate 路径 | 0 依赖 |

**选择与理由**：在现有交付器上做小重构而非新写框架；新增统一编号骨架、双语 README、00.ReadMe.html 与 MD5；旧路径保留兼容映射，确保 4 个已通过 gate 不回归。

## T7-E 工程化与商业化收尾（2026-12-17）

| 候选 | 许可证 | 星数 / 最近更新时间 | 能否直接满足 | 体积与依赖代价 |
|---|---|---|---|---|
| 现有 `omicsflow gate` 扩展 | 本项目 MIT | — | 是：新增 sc_/sp_ 条目与当量检查 | 0 依赖 |
| 现有 `omicsflow quote` 扩展 | 本项目 MIT | — | 是：新增 scrna/spatial 工时模型 | 0 依赖 |
| 自动许可证扫描（`importlib.metadata` + R `packageDescription`） | 标准库/已有 | — | 是：生成 `THIRD_PARTY_LICENSES.md` | 0 依赖 |
| `pip-licenses`/`reuse` | MIT / Apache-2.0 | 未装 | 可用但需新增依赖；已有审计脚本足够 | 不采用 |
| 干净克隆演练 | 本机 git/uv | — | 是：两次记录耗时（T6 遗留） | 0 依赖 |
| 申请/购买商业数据库（KEGG/NetMHC 等） | 商业许可 | — | 本轮明确不做，避免新增付费依赖 | 不采用 |

**选择与理由**：全部复用既有工程组件，新增 sc/spatial 当量、许可证矩阵、报价模型、客户文档与 CI smoke；未实测项按 `[~]` 如实标注。

## T7-A 单细胞引擎（2026-12-17，子 Agent A）

### 候选调研（每项 ≥5 个候选）

| 需求 | 候选（许可证） | 结论 | 商用/再分发 | 集成方式 |
|---|---|---|---|---|
| 单细胞核心（读入/QC/HVG/PCA/图/聚类） | scanpy 1.12.6 (BSD-3-Clause)、Seurat 4/5 (GPL-3，本机未装成功)、SingleCellExperiment+scran+scater (GPL-3)、scvi-tools (BSD-3，本机未装)、CellTypist (MIT，本机未装) | 采用 scanpy+anndata (BSD-3)；R 侧用 scran/scater 作独立参考 | scanpy/anndata BSD 可商用；R GPL 系仅独立进程调用 | Python 运行时依赖（pip 安装） |
| 双细胞检测 | scrublet 0.2.3 (MIT，本机已装)、scDblFinder 1.26.9 (GPL-3，R，已装)、DoubletFinder (GPL-3，R，未装)、scds (GPL-3，未装)、solo/Scrublet 类 (BSD/MIT 变体，未装) | 主用 scrublet，独立对照 scDblFinder | MIT 可商用；scDblFinder GPL 仅独立调用 | Python 运行时 + R 独立脚本 |
| 批次整合 | Harmony (harmonypy 2.1.0，**GPL-3.0-or-later**，本机已装)、scVI (scvi-tools BSD-3，未装)、BBKNN (BSD-3，未装)、Seurat CCA/RPCA (GPL-3，未装)、Scanorama (MIT，未装)、FastMNN/batchelor (GPL-3，未装) | 采用 harmonypy（交付流程中运行时调用；不复制其代码进 MIT 核心仓库；已在 `docs/THIRD_PARTY_LICENSES.md` 由 E 汇总）；scVI 未装故未做 | harmonypy GPL：仅作为外部依赖运行时调用，须在商用交付许可清单中披露；替代 scVI/BBKNN 为 BSD 候选 | `omicsflow/scrna/preprocess.py` 内 `import harmonypy`，不 vendoring |
| 聚类 | Leiden via leidenalg 0.12.0 (GPL-3) + igraph 1.0.0 (GPL)；Louvain (GPL)；scran SNN+igraph (GPL-3，R)；mclust (GPL，未装)；HDBSCAN (BSD-3，未装) | 采用 leidenalg+igraph；R 参考用 scran+igraph | GPL runtime dependency，仅调用 | pip 依赖 + R 独立脚本 |
| 标志基因/差异 | scanpy Wilcoxon (BSD-3)、scran findMarkers (GPL-3)、Seurat FindAllMarkers (GPL-3)、edgeR (GPL-2，R)、DESeq2 (LGPL-3，R) | 采用 scanpy Wilcoxon；R 对照 scran findMarkers | 仅调用 | 运行时/独立进程 |
| 细胞注释 | 内置公开 PBMC marker 面板（本项目 MIT，规则 §2.1 允许的回退）、SingleR 2.14.2 + celldex 1.22.0 MonacoImmuneData (GPL-3，R，已装)、CellTypist (MIT，模型许可未核，未装)、scType (GPL-3，未装)、Garnett (GPL-3，未装)、Azimuth (GPL-3，未装) | 主用内置 marker 面板（簇级比值置信度，低置信度标未注释）；外部用 SingleR+Monaco 做参考一致性诊断（簇级多数 0.934，逐细胞 0.562 已如实记录） | 内置面板可商用；SingleR/celldex GPL 仅独立调用 | Python + R 独立脚本 |
| 伪批量 DE | PyDESeq2 0.7.0 (MIT，已装)、DESeq2 1.52.0 (LGPL-3，R，已装，回退)、edgeR 4.10.7 (GPL-2，R，已装)、limma-voom (GPL-3，R，未用)、muscat 1.26.0 (GPL-3，R，已装，未用) | 主用 PyDESeq2；回退 R DESeq2（已用模拟数据实测：显著集合 21/21 一致、log2FC 相关 0.99999） | MIT/LGPL 仅独立调用 | `scripts/scrna/pseudobulk_deseq2.R` |
| 细胞比例 | 本项目 beta-binomial 检验（MIT）、scCODA (BSD-3，未装)、propeller/speckle (GPL-3，未装)、DirichletReg (GPL，未装)、ANCOM-BC2 类 (GPL，未装) | 采用自写 beta-binomial（每组 ≥3 样本才检验，样本不足仅描述） | 自写可商用 | 纯 Python |
| 模拟真值 | splatter 1.36.0 (GPL-3，已装)、scDesign2/3 (MIT/GPL?，未装)、symsim (GPL-3，未装)、Splatter 对照 z-method、powsimR (GPL-3，未装) | 采用 splatter 1.36.0 固定 seed，脚本入库、数据放 `.cache/` | GPL 仅本机独立调用 | `scripts/scrna/simulate_splatter.R` |
| 轨迹（探索性） | scanpy PAGA/DPT (BSD-3)、monocle3 (GPL-3，未装)、slingshot (GPL，未装)、CellRank (BSD-3，未装)、TSCAN (GPL，未装) | 采用 scanpy PAGA/DPT，图注标“探索性” | BSD 可商用 | Python 运行时 |
| 细胞通讯 | LIANA (GPL-3，未装)、CellPhoneDB (BSD?，未装)、NicheNet (GPL-3，未装)、squidpy ligrec (BSD-3，未装)、CellChat (GPL-3，未装) | 本轮不执行，`12.CellCellCommunication` 标 `[~]` | 未引入 | — |

### 实际操作

- Python 环境：新建 `.venv-sc`（uv，Python 3.12.14），不修改 `.venv`；导出 `requirements-sc.lock`（165 行，scanpy==1.12.6、anndata==0.13.5、scrublet==0.2.3、harmonypy==2.1.0、leidenalg==0.12.0、igraph==1.0.0、pydeseq2==0.7.0、gseapy==1.3.2、scikit-learn==1.10.0）。未安装 scvi-tools / celltypist / decoupler / pertpy / scCODA（不使用即不引入）。
- R 包（独立进程调用，不拷代码）：SingleCellExperiment 1.34.0、scran 1.40.0、scater 1.40.2、scDblFinder 1.26.9、splatter 1.36.0、SingleR 2.14.2、celldex 1.22.0、muscat 1.26.0、edgeR 4.10.7、DESeq2 1.52.0、scrapper 1.6.3、igraph 2.3.4；Seurat 未安装成功（以 scran/scater 路线完成参考对照）。
- 许可证注意：harmonypy 2.1.0 为 GPL-3.0-or-later（非先前假设的宽松许可），仅作为运行时依赖调用、未复制源码；若客户不接受 GPL 运行时依赖，可切换 scVI/BBKNN（BSD-3，尚未安装验证，已列路线图）。leidenalg/igraph 同为 GPL 运行时依赖。scrublet 0.2.3 的元数据 License 为 UNKNOWN，但其 dist-info LICENSE 为 MIT（已核对）。
