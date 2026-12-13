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
  TODO O21 与 Gemini 评审都点名要它；它是这个需求里最成熟、最常用的实现。
  接入后删掉了原来手写的"逐个 `ax.annotate`"循环，只保留 `ax.text` 生成标签再交给 `adjust_text`（小重构，不是堆叠）。
- 坐标轴边距（`AXIS_MARGIN = 0.10`，`ax.margins`）与热图文字按亮度取色（`0.2126R + 0.7152G + 0.0722B > 0.5`
  用深色字，否则白字）：matplotlib 原生 API 已有，不引入任何库。
- 富集条形图高度 `max(2.2, 0.7 × 基因集数)`：这是对**已有** `enrichment_barplot` 的一行改动，不是新增图种。

**没选的为什么没选**

- textalloc：功能等价、许可证等价，但星数与使用面远小于 adjustText（126 对 1667），
  且 adjustText 已是评审与 TODO 指定项；没有做两套小样对比（不是"不确定怎么选"的情形）。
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

- 2024.1.Hs / 2023.1.Hs：同一发布线的不同版本；TODO 点名 `h.all.v2023.*`，取该发布线里最新的 2023.2。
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
不含任何数字——crosscheck 包里没有覆盖"热图取了多少个基因"的主张，按 TODO 的要求不往报告文字里加新数字；
基因数只体现在图里。
