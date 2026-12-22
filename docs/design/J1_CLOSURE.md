# J1 遗留 P1 清零记录（2026-12-19 复核）

依据：`docs/design/REVIEW_V2_BLIND.md` 三项 P1。以下为修复后的可复核证据；原盲评报告不改写。

## P1-1 六个模态报告模板分裂 → 已统一报告壳

- 新增 `omicsflow/report_shell.py`：单一来源的 `SHELL_CSS`、`MODALITY_LABELS`、`render_shell()`、`module_check()`、`check_bar()`、`section_title()` / `section_en()` 标题规则。
- 六个模态全部接入同一报告壳（只替换内容块）：
  - bulk RNA-seq：`templates/report.html.j2` / `report_en.html.j2` 改用 `shell_css`，统一 `.cover-grid/.cover-checks/.module-check/nav.toc/.table-wrap/figure/footer` 与眉题、TOC、页脚；
  - 16S amplicon / metabolomics / multi-omics：`gate.py::_render_gate_html()` 调用 `render_shell()`；
  - scRNA：`omicsflow/scrna/report.py` 调用 `render_shell()`；
  - 空间：`omicsflow/spatial/report.py` 调用 `render_shell()`。
- 统一后的共同结构（见 `docs/design/CONTACT_SHEET_MODALITIES.png` 与 6 张 `docs/screenshots/2026-12-18/modality_*_1440_light.png`）：
  - 眉题：`OmicsFlow · <中文报告名> / <English report name>`（英文报告为英文）；
  - 标题层级：`h1 = 数据集名`，`p.subtitle = 报告副题`，右上统一 `<dl class="cover-facts">` 指标网格；
  - 顶部统一 `.cover-checks` 核对概览 + `.module-check` 双语模块清单；
  - TOC：中文报告 `中文 / English`（`目录 / Contents`），英文报告英文；
  - 正文：`h2` 固定 `中文 / English`（英文报告英文），`figure` / `.table-wrap` / `.check-bar` / `.qc-callout` / `footer` 同类组件同源 CSS；
  - 页脚统一双语免责声明（自动生成、单文件自包含、无外部资源、仅复述计算输出）。
- 验证：
  - `PYTHONPATH=. .venv/bin/python -m unittest tests.test_gate.GateHelpersTest tests.test_report -v`：15 tests OK；
  - `PYTHONPATH=. .venv-sc/bin/python tests/smoke_sc_spatial.py`：scrna/spatial 报告正常写出；
  - `resource-guard` 串行重跑 6 个 gate 数据集（650.7s）：6/6 通过（rnaseq 1 项既有 edgeR 低显著数偏差、scRNA 2 项既有偏差，阈值未改）；
  - `node tests/e2e/run_modality_shots.mjs`：6 张模态首屏重拍，`errors=[]`，`overflow_x=false`；`scripts/design_modality_sheet.py` 生成 `CONTACT_SHEET_MODALITIES.png` 与 `CONTACT_SHEET.png`。

## P1-2 1440 五模态卡片英文断词 → 已修复

- `web/src/style.css`：`.mod-list` 默认由 5 列改为 3 列（1440 下自然 3+2，与 1024 一致），英文卡宽充足；
- `web/src/main.ts`：模态英文标签中的 `-` 使用不换行连字符 `‑`，配合 `word-break:keep-all; overflow-wrap:normal`；
- 重建 `web` 并重拍：`docs/screenshots/LATEST_HOME_desktop.png` 中卡片标题 `SINGLE-CELL RNA`、`MULTI-OMICS (MultiOmics-GL)` 等完整单行，无断词/溢出；`design_shots_report.json` `overflow_x=[]`、`errors=[]`。

## P1-3 390 宽表格右缘贴边 → 已修复

- `web/src/style.css`（≤560px）：保留横滑渐隐 mask 与右内边距，并为 `#table-preview,#tree-table` 增加 `margin-right:10px; max-width:calc(100% - 10px)`，确保表格滚动容器收在内容网格内；
- 重拍 `docs/screenshots/2026-12-18/tables_390_light.png`：390px 截图实测表格裁剪边界在 x≈365（页面纸底延续至 389），右侧约 25px 留白；`shots_report.json` 54 张截图 `overflow_x=[]`。

## 仍未改（原盲评 P2，非本轮 J1 P1）

归档页桌面端目录树重复、辅助字号偏小、图版墙“A”角标外置、run 页阶段反馈预览、390 查看器留白等 P2 体验项未逐项重构；不虚报已修。完整分析环境 `.venv-sc` 下 gate 真值对照、parity 与 clean-clone 证据见 `docs/V2_ACCEPTANCE.md`、`docs/PARITY_LEDGER.md §11`。
