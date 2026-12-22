# 报告 v2 版式规范（REPORT_V2）

> 适用范围：RNA-seq 双语 Jinja 报告（`omicsflow/templates/report.html.j2`、`report_en.html.j2`）、scrna 报告生成器（`omicsflow/scrna/report.py`）、spatial 报告生成器（`omicsflow/spatial/report.py`）。
> 图件本身由绘图模块按主题重生成；本层只负责版式、核对条、图注与打印样式，不回退绘图模块。

## 1. 视觉 token（与 Web 工作台同源）

| 用途 | 值 | 说明 |
|---|---|---|
| 纸底 paper | `#f6f3ec` | 屏内页面底色；打印时转白 |
| 墨色 ink | `#1d1d1b` | 正文与标题主色 |
| 细线 rule | `#c9c3b6` | 分隔线、表格线 |
| 强调色 accent | `#8c2f1b` | 面板字母、图号、核对标签、重点提示 |
| 通过 ok | `#2f6f4e` | 核对条状态 |
| 待核 warn | `#a56a16` | 部分核对/探索性模块 |
| 未通过 fail | `#a32d28` | 存在 REFUTED |
| 未运行 skip | `#777` | 模块未运行 |

- 标题字体：`Georgia, "Songti SC", "Noto Serif CJK SC", serif`；正文字体：系统无衬线栈（`-apple-system, "PingFang SC", "Noto Sans SC", ...`）。
- 气质：期刊编辑部风——细线分隔、大留白、图为主角；无紫蓝渐变、玻璃拟态、卡片海。
- 本规范只描述版式；视觉设计稿不写入 `docs/design/`。

## 2. 页面结构

### 2.1 封面（cover）

- 项目名（h1）、模态 kicker、双语副标题。
- 关键 meta：细胞/spot 数、基因数、簇/域数、生成时间（按模态取真实字段）。
- **模块核对清单**（`module-check`）：逐条列出已运行/未运行模块，灯形 + 标签 + 状态文字。
- **计数行**：版面页数、图件幅数（双语）。计数必须来自本次真实生成物，不得硬编码：
  - `n_figures` = figures manifest 条目数；
  - `n_pages` = 2（封面 + 目录）+ 实际渲染的 h2 小节数（spatial 按成稿统计；scrna 按目录条目数）。

### 2.2 目录（nav.toc）

- 双语小节标题，锚点跳转；两栏排版，窄屏单栏。

### 2.3 模块小节（section / module）

每个分析模块小节包含：

1. **核对条**（`check-bar`）：灯形（`●`）+ 状态标签 + 核对文字。状态四态：
   - `ok` 通过：全部主张 VERIFIED、0 REFUTED；
   - `warn` 待核：存在 partial 或探索性模块；
   - `fail` 未通过：存在 REFUTED；
   - `skip` 未运行：核对未执行。
   灯形与文字双编码（颜色 + 文字标签），不仅靠颜色区分。
2. **图版**（figure / plate-head）：
   - 面板字母 `A`、`B`、`C`…按报告阅读顺序连续编号（不按 manifest 原始序号）；
   - 图号（图 1、图 2…）与面板字母并列；
   - 统一图注四行：标题 / 方法 / 如何阅读 / 数据文件；另附原 caption 双语说明。
3. **解读留白**（`client-zone`）：虚线框 + 书写横线，留给项目负责人填写生物学解读；报告正文不下生物学结论。

### 2.4 附录与声明

- 方法学附录：完整中英文方法（`methods_zh.md` / `methods_en.md`），报告内给摘要与版本指针。
- 可复现信息：软件版本、参数、随机种子；参考实现对照（engine_reference.json）与重复运行一致性如实引用，缺文件时不编造数字。
- 数值核对小节：主张包位置、VERIFIED/REFUTED 计数、偏差明细。
- 局限与免责声明：计算输出陈述、非临床诊断；客户数据不出本机。

## 3. 打印样式（A4）

- `@page { size: A4; margin: 16mm 15mm }`。
- `h2` 分页避免小节标题孤悬页尾；首个 h2 不强制分页。
- `figure`、`table`、`details` 设置 `break-inside: avoid`，防止图版/表格截断。
- 打印时纸底转白，链接去色。
- 屏内保留响应式断点（窄屏单栏、封面网格堆叠）。

## 4. 双语与编号契约

- 报告正文中英对照；标题、图注、表注双语并列。
- RNA 模板沿用既有小节编号体系（1.实验设计 … 10.免责声明；英文同构），既有测试断言依赖该编号，不得改回自由标题。
- 图件在同一份报告内不得出现两种图风；图风统一由绘图模块主题保证。

## 5. Manifest 字段与路径别名

图版信息来自 figures manifest，条目须含：

| 字段 | 用途 |
|---|---|
| `title_zh` / `title_en` | 图版标题 |
| `caption_zh` / `caption_en` | 补充图注 |
| `how_to_read_zh` / `how_to_read_en` | 「如何阅读」行 |
| `file_png` / `path` | PNG 路径：优先 `file_png`，回退 `path` |
| `file_pdf` / `pdf` | PDF 路径：优先 `file_pdf`，回退 `pdf` |

- scrna/spatial 报告内图件内嵌为 base64 data URI；独立 gallery（`figures.html`）走相对路径。
- 报告 HTML 不引用任何外部 CSS / JS / 字体 / CDN；离线双击可用。

## 6. 验证记录

- 单元测试：`.venv/bin/python -m unittest tests.test_report tests.test_deliver tests.test_demo`；`BilingualReportTest` / `TemplatesTest` / `QuoteTest` 通过。
- 模态测试：`.venv-sc/bin/python -m unittest tests.test_scrna_delivery tests.test_scrna`；`tests/smoke_sc_spatial.py` 端到端通过（scrna + spatial 交付包生成、报告与 ReadMe 在位）。
- 真实/合成包复验：
  - spatial 合成包（576 spot × 300 gene）：19 图 `<img>` 计数与 manifest 相等；面板字母 A–S 连续；核对条、图注、解读留白、A4 打印 CSS、离线检查通过。
  - scrna 合成包：18 图计数与 manifest 相等；面板字母 A–R 连续；核对条、目录、解读留白、打印 CSS、离线检查通过。
  - 真实包（gate_sc_pbmc3k、gate_sp_final/sp_dlpfc、scrna_runs/pbmc3k_final）浏览器清单含真实 tsv/png，无外链。

## 附：figures_manifest 路径约定（兼容说明）

- 新模态（scrna/spatial）与 MultiOmics-GL/amplicon/metabolomics 旧包使用相对 delivery 根的 `figures/...` 路径；bulk RNA-seq 旧包使用相对 manifest 所在目录的裸文件名。
- 为避免改动已验收 gate 交付包与 Provenio 期望图数（18/13/15/2），渲染器同时支持双基目录回退（`delivery/rel` 或 `manifest_dir/rel`）；新交付包建议统一 `figures/` 前缀，旧包保持兼容。
