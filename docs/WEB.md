# 本机 Web 工作台（WEB）

> 目标：演示与客户自助都能「选数据 → 看检测 → 选分组 → 点运行 → 看进度 → 浏览结果 → 下载交付包」。数据全程留在本机（仅绑定 127.0.0.1），不重写分析逻辑，所有分析通过子进程调用 `omicsflow` CLI。

## 启动

```bash
cd <仓库根目录>
PYTHONPATH=. .venv-sc/bin/python -m omicsflow serve --host 127.0.0.1 --port 8791 --workspace .cache/web_workbench
# 浏览器打开 http://127.0.0.1:8791
# 旧只读查看器保留：加 --legacy
```

前端构建（已产出 `web/dist/`，可直接服务）：

```bash
cd web && npm install && npm run build   # tsc --noEmit && vite build
```

## 架构

- **后端**：`omicsflow/web/app.py`（FastAPI，MIT）+ `omicsflow/web/cli.py`。端点：`/api/health`、`/api/meta`、`/api/projects`、`/api/upload`、`/api/detect`、`/api/estimate`、`/api/runs`、`/api/runs/{id}`、`/api/runs/{id}/cancel`、`/api/runs/{id}/logs`（SSE `/logs/stream`）、`/api/runs/{id}/result`、`/api/runs/{id}/plotdata`、`/api/runs/{id}/plotdata.html`、`/api/runs/{id}/tables/{rel}`、`/api/runs/{id}/file/{rel}`、`/api/runs/{id}/download`（zip + `X-Zip-SHA256`）、`/api/compat`、`/api/settings`。
- 任务持久化：`<workspace>/runs.json`；单 worker `ThreadPoolExecutor(max_workers=1)` 串行执行；上传只写 `<workspace>/uploads/<upload_id>/`；运行目录 `<workspace>/runs/<run_id>/{work,delivery}`。
- **执行器**：`scrna`、`spatial`、`amplicon` 直接子进程调用 CLI；`rnaseq` 上传走 `project init --yes` + `project run`，内置走 `omicsflow demo --out … --work …`；`spatial` 内置 `sp_mouse_brain`/`sp_simulated`；`amplicon` 内置 `.cache/gate_probe/dietswap_{table,obs}.tsv`（`--skip-da`）；`metabolomics` 尚未接入执行器（前端可估算但运行会给出未接入错误）。
- **前端**：`web/`（Vite 5 + 原生 TypeScript，无框架），三栏信息架构：左栏导航与项目列表（模态徽标/最近运行/状态）、中间向导/运行/结果/对照/设置、右栏历史与路径提示。Plotly.js 交互图（>5 万点自动 `scattergl`）；独立自包含 HTML 由 `/api/runs/{id}/plotdata.html` 输出。
- **视觉方向**：期刊编辑部风——衬线标题（Georgia + 中文宋体）+ 无衬线正文，纸底 `#f6f3ec`，单一强调色 `#8c2f1b`，细线分隔、大留白、图为主角；无紫蓝渐变/玻璃拟态/卡片海；禁止 Streamlit/Gradio。

## 页面与能力

1. 新建分析向导：模态卡片（scrna / spatial / rnaseq / amplicon / metabolomics）→ 拖拽或选择文件/文件夹（或内置公开示例）→ 自动上传检测「能不能分析」与原因、可用列 → 设计与参数（分组列、样本列、批次列、对照/目标组、KDE K 等）→ 预估耗时/内存与伪重复/去卷积/探索性提示 → 运行。
2. 运行页：分步进度（7 步 scrna / 6 步 spatial 等）、实时日志（折叠）、中止、失败的可读原因（最后 25 行日志）与下一步提示。
3. 结果浏览：数值核对徽章（VERIFIED/REFUTED）、参考实现一致度、MD5.txt 校验、图数、偏差明细；图库缩略图 + 大图 lightbox（图注与「如何阅读」）；表格预览与导出；Plotly 交互图；编号目录树点击预览；打开 `report.html`；下载交付包 zip 并显示哈希。
4. 与诺禾对照页：读取 `omicsflow/web/compat.json`（与 `docs/DELIVERY_LAYOUT.md` 同源），展示 有/部分/无 计数与逐项说明。
5. 设置：中/英切换（界面标签；报告本身双语）、环境自检（Python/R/包版本/路径/端点）。

## 验收证据（Playwright E2E，本机 Chrome channel）

脚本：`tests/e2e/run_e2e.mjs`；报告：`tests/e2e/e2e_report.json`（留档副本 `docs/WEB_E2E_REPORT.json`）；截图目录：`tests/e2e/screenshots/`，关键截图已复制到 `docs/images/web/`。

- 场景：全新工作区启动 `omicsflow serve --workspace .cache/web_workbench_e2e`。
  1. **PBMC3k 子集（700 细胞，10x mtx）上传**：自动检测通过 → 运行 → 自动跳到结果页 → 图库 21 张（≥12）→ 数值核对 91/91 VERIFIED、MD5 通过（98 文件）→ 表格预览 80 行 → Plotly 交互图 8 traces（UMAP）→ 自包含 HTML 4.6 MB → 报告 HTTP 200（1.4 MB）→ zip 下载并用 SHA-256 校验与 `X-Zip-SHA256` 一致。
  2. **RNA-seq 内置公开 demo**：运行成功，图库 18 张（本次 17.1 s）。
  3. **16S 内置 dietswap 示例**：CLI 运行成功（本次 2.9 s）；**图库 0 张**——独立 `omicsflow amplicon` CLI 目前只输出原始表、未生成统一骨架/图件（见 `docs/DELIVERY_LAYOUT.md`），Web 结果页可打开但无图库，此点不写成「有图」。
- 耗时（最终重跑实测，E2E 同时运行 gate 时略有竞争）：PBMC3k 子集运行 38.1 s；RNA-seq demo 17.1 s；16S 2.9 s。与诺禾模块对照页实测 53 行：有 32 / 部分 4 / 无 17。
- 三档视口截图（自评：辨识度/层级/密度节奏/图形语言/细节）：
  - `docs/images/web/result_1440.png`（5/5/5/5/4）
  - `docs/images/web/result_1024.png`（5/4/4/5/4）
  - `docs/images/web/result_390.png`（4/4/4/4/4；已修长标题换行与导航挤压）
  - `docs/images/web/03_run_progress_1440.png`、`04_result_gallery_1440.png`、`07_compat_1440.png`

## 已知限制

- 16S/代谢组/RNA-seq 旧交付骨架与第二档图件尚未重排进 Web 目录树（见 `docs/DELIVERY_LAYOUT.md`）；16S 独立 CLI 无图库。
- `spatial` 的配体受体在 gate 确定性模式下为 `not_run`；网页独立运行可能因网络超时显示 `not_run`/失败状态但不阻塞交付。
- 空间交互图读取 `04.Clustering_SpatialDomains/spatial_domains.tsv`；scRNA 交互图读取 `05.DimReduction_Clustering/clusters.tsv`。
- Web 仅绑定回环地址；非回环 `--host` 由 `omicsflow/web/cli.py` 拒绝。
