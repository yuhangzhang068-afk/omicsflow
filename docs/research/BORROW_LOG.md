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
