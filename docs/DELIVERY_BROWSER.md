# 离线交付目录浏览器（DELIVERY_BROWSER）

> 交付包根目录的两份入口文件：`00.ReadMe.html` 与 `result_tree.html`，内容完全一致。双击即可在 `file://` 下打开，无服务端依赖、无 CDN、无外部请求。
> 渲染器：`omicsflow/deliver.py` 的 `render_delivery_browser()`；旧版纯静态 `_render_tree` 已移除。

## 1. 界面结构

- **顶栏**：项目名、模态、文件数 / 图件数 / 生成时间 / OmicsFlow 版本。
- **左侧编号目录树**：按交付包顶层编号目录分组（`01.RawData`、`02.QC`、…），目录可展开，列出文件名与字节数；另有「图集 / Figures」入口。
- **右侧预览面板**：
  - 图片：相对路径直接预览；
  - 表格（tsv/csv）：按需 fetch 后渲染为 HTML 表；
  - 文本/JSON/YAML：按需 fetch 后以等宽 `<pre>` 展示；
  - HTML：iframe 内嵌 + 新窗口打开链接；
  - 图集：卡片网格，点击进入单图版（标题 / 方法 / 如何阅读 / 数据文件）。
- **导读区**：交付说明（notes）、警示（warnings）、术语表（glossary）以静态块渲染在目录树下方；可由 `guide_html` 注入额外 HTML。

## 2. 清单快照（inventory）

- 生成时扫描磁盘真实文件，清单快照内嵌于 `<script type="application/json" id="inventory">`，键结构：
  - `title` / `modality` / `generated` / `omicsflow`
  - `dirs`：`[{name, files: [{path, name, bytes, kind}]}]`，编号目录按序号优先排序；
  - `figures`：manifest 图件摘要（见 §4）；
  - `stats`：`{files, bytes, figures}`；
  - `guide`：`{notes, glossary, warnings}`。
- JSON 内嵌时 `<`/`>` 转义为 `\u003c`/`\u003e`，避免提前闭合脚本标签。

## 3. 扫描规则

- 浏览器自身写入的文件不进入清单（`BROWSER_SELF`）：`00.ReadMe.html`、`result_tree.html`、`MD5.txt`、`delivery.json`。
- 跳过垃圾目录（`BROWSER_SKIP_DIRS`）：`.nextflow`、`work`、`tmp`、`__pycache__`、`.git`、`.DS_Store`；`.DS_Store` 文件单独剔除。
- 文件类型由后缀判定（`_kind_of`）：
  - 图片：`.png .jpg .jpeg .gif .svg .webp`
  - 表格：`.tsv .csv .tsv.gz .csv.gz`
  - 文本：`.md .txt .json .yaml .yml`
  - HTML：`.html`
  - 其余：`file`。

## 4. 图件字段与路径别名

浏览器从 `figures/figures_manifest.json` 读取图件；路径做别名兼容：

| 清单字段 | 回退字段 | 用途 |
|---|---|---|
| `file_png` | `path` | PNG 相对路径（图集与图版预览） |
| `file_pdf` | `pdf` | PDF 相对路径（预留） |

图版摘要保留 `id`、`type`、`title_zh/title_en`、`caption_zh/caption_en`、`how_to_read_zh/how_to_read_en`。

## 5. 离线保证

- CSS 全部内联于 `<style>`；JS 全部内联于 `<script>`；不引用外部字体、样式表或脚本。
- 图片走相对路径；表格/文本按需 `fetch`；当浏览器在 `file://` 下拦截直接读取时，面板给出降级提示（建议用 Excel / pandas / 文本编辑器打开），不报错阻断。
- 交付包校验：两份入口文件字节一致；清单含真实 tsv/png；产物中不得出现 `http://`、`https://`、`<script src`、`<link `、CDN 地址。

## 6. 复用入口与参数

`render_delivery_browser(package, *, meta, figures, title, modality, notes, glossary, warnings, guide_html)`：

- `meta`：`delivery.json` 解析后的记录（项目名、创建时间、模态）；
- `figures`：manifest 列表；缺省时由 `_read_figures_manifest()` 从包内读取；
- `title` / `modality`：覆盖顶栏标题与模态；
- `notes` / `warnings` / `glossary`：导读区条目；
- `guide_html`：额外注入的静态 HTML 导读块。

桥接入口：

- RNA / 旧模态：`refresh()` 内调用渲染器；
- scrna：`omicsflow/scrna/delivery.py`（`write_top_readme` / `write_result_tree`）；术语表保留在 `SCRNA_GLOSSARY`；`write_result_tree` 仅在浏览器缺失时重渲染，保留导读内容；
- spatial：`omicsflow/spatial/delivery.py`，传入 notes / warnings / glossary / manifest。

## 7. 验证记录

- 单元测试：`tests/test_deliver.py`（浏览器为离线单文件；清单排除自身并列出真实文件；内嵌图件并解析 PNG 别名）。
- 真实包复验（临时副本，不改动原包）：
  - `gate_sc_pbmc3k/.../delivery`：105 文件、21 图、16 目录；
  - `gate_sp_final/sp_dlpfc/.../delivery`：84 文件、20 图、13 目录；
  - `scrna_runs/pbmc3k_final`：105 文件、21 图、16 目录；
  - 三份清单均含真实 tsv/png；两份入口文件一致；无外链。
