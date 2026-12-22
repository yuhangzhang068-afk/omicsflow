# OmicsFlow 运维手册（OPERATIONS）

目标读者：在本机/内网工作站部署与维护 OmicsFlow 的工程师。核心原则：**本地优先、可重建、可回滚、数据可携带**。

## 1. 部署

### 1.1 环境要求

- macOS/Linux（Windows 未验证）；Python ≥3.12（基础 `.venv` 3.13，scRNA/空间 `.venv-sc` 3.12）；Node.js 22（仅重构建 Web 前端时）；R 4.6.1（可选；16S DA、部分参考对照需要）；uv；约 15 GiB 磁盘给缓存/环境。
- 基础安装：`./scripts/bootstrap.sh`（`requirements.lock --require-hashes` + `renv.lock` 还原到项目内 `.Rlibrary`）。
- scRNA/空间/Web 额外环境（本仓库实测）：`uv venv --python 3.12 .venv-sc` + `uv pip install --python .venv-sc/bin/python -r requirements-sc.lock` + `-e .[sc,spatial,web]`。
- 启动 Web：`PYTHONPATH=. .venv-sc/bin/python -m omicsflow serve --host 127.0.0.1 --port 8791 --workspace .cache/web_workbench`；前端构建 `cd web && npm ci && npm run build`（产物 `web/dist/`）。
- 不安装 Docker、不写系统目录、不全局 pip/npm 安装。

### 1.2 配置项

- 环境变量：`OMICSFLOW_BIN`（Provenio 指向 CLI）、`OMICSFLOW_CROSSCHECK_ROOT`/自动发现 `../agent-crosscheck` 或 `.cache/vendor/agent-crosscheck`、`OMICSFLOW_PYTHON`（演练脚本）、`UV`（bootstrap）。
- Web workspace：`--workspace <dir>` 保存 `runs.json`、`uploads/`、`runs/<run_id>/`；只允许回环地址。
- 缓存目录 `.cache/`：公开数据、gate 运行、临时演练。可整体删除后重新下载（`docs/DATASET_PROVENANCE.md` 记录 URL/许可证/sha256）；删除前不影响已交付包。

## 2. 备份与恢复演练

### 2.1 备份对象

1. 交付包：`results/`、客户交付目录、`demo_ready/`（演示）；必须连同 `delivery.json`、`figures_manifest.json`、`MD5.txt`、`crosscheck_pack/`。
2. 项目定义：`project.yaml`、`run_manifest.json`、`inputs/`、checkpoints。
3. Web 工作区：`runs.json`、`runs/*/delivery`；不要备份 `uploads/` 中的客户原始数据到未授权位置（按合同）。
4. 代码/文档：git 仓库（不推送远端时用本地 bare mirror/离线 tar）；`.cache/vendor/agent-crosscheck` 固定 commit。

### 2.2 备份命令（离线 tar）

```bash
tar -czf backup_$(date +%Y%m%d_%H%M%S).tgz \
  results/client_project project.yaml run_manifest.json inputs
sha256sum backup_*.tgz > backup_*.sha256   # macOS: shasum -a 256
```

### 2.3 恢复演练（可复现脚本 `scripts/backup_restore_drill.py`）

步骤：tar 打包交付包 → 复制到临时目录并解包 → `MD5.txt`/`delivery.json` 校验 → 重跑 crosscheck verify → 记录耗时、文件数、哈希。
实测（2026-12-18，`python3 scripts/backup_restore_drill.py`）：详见 `docs/BACKUP_RESTORE_DRILL.md`。验收标准：恢复后文件数一致、MD5 全通过、crosscheck `refuted=0`。

### 2.4 回滚

- 交付包回滚：保留上一版目录（按时间戳），新版本不原地覆盖；用 `delivery.json` 的 `created`/文件名区分。
- Web 运行回滚：`runs.json` 记录 run 状态与路径；中止运行用 UI 取消或 `POST /api/runs/{id}/cancel`；残留子进程按 `runs/<id>/pid.json`（若有）定位，kill 后从 `runs.json` 删除记录并保留日志目录供排查。
- 代码回滚：`git revert <commit>`；不 push；版本号回退只改 `omicsflow/__init__.py` 并更新 CHANGELOG。

## 3. 排障 10 条（按优先顺序）

1. **`bootstrap.sh` 找不到 uv**：设置 `UV=/path/to/uv` 或把 `~/.local/bin` 加入 PATH；本机无网络时改用已有 `.venv` 并核对 `requirements.lock`。
2. **`omicsflow` 命令找不到**：用 `PYTHONPATH=. .venv/bin/python -m omicsflow ...` 或 `.venv-sc/bin/python -m omicsflow ...`；检查是否在仓库根目录。
3. **`ImportError: scanpy/squidpy`**：scRNA/空间需 `.venv-sc` 而不是基础 `.venv`；按 `requirements-sc.lock` 安装 `.[sc,spatial,web]`。
4. **16S 差异失败**：确认 `Rscript` 可用、R 包（ALDEx2/ANCOMBC/MaAsLin2/LINDA 等）从 `.Rlibrary` 加载；检查 `table.tsv` 首列 feature_id、`observations.tsv` 列名；看 `4.Differential/analysis/amplicon.json` 的 `da.methods.*.status`。
5. **gate 某数据集失败**：读 `gate_report.json` 的 `failures` 与 `criteria`；确认阈值未被修改；复现失败看 `run1/`/`run2/` 日志；缓存文件 sha256 不符时重新按 `docs/DATASET_PROVENANCE.md` 下载。
6. **crosscheck `REFUTED`**：读 `verify_report.json` 对应 claim id；核对生成端字段（[docs/CROSSCHECK_FIELD_RESPONSE.md]），不要手改 `claims.json`；修 `claims_pack.py` 或模态 crosscheck 生成器后重跑。
7. **Web 启动失败/端口占用**：`lsof -nP -iTCP:8791 -sTCP:LISTEN`（macOS/Linux）查旧进程；换 `--port 8792`；非回环 `--host` 会被拒绝（安全设计）。清理旧 workspace 前停服务并备份 `runs.json`。
8. **Web 运行卡住/取消无效**：查 `<workspace>/runs/<run_id>/work/*.log` 与进程；worker 单线程串行，若子进程不退出按 `runs.json` 与进程命令行精确匹配后终止；不要删除 `runs.json` 之外的单文件。
9. **报告打不开/图缺失**：新模态检查 `report.html` 与 `99.Report/report.html` 是否存在、`figures/figures_manifest.json` 中 `path`/`file_png` 是否存在；旧包看 `6.Report/report.html`；`chmod`/空间不足也会导致 base64 嵌入失败。
10. **磁盘/内存压力**：清理可再生成 `.cache/`（保留 `datasets` 来源记录；重新下载需网络）与旧 `tests/e2e/download_*.zip`；大样本单细胞优先 `--subsample`（记录抽样）；限制并发（gate 与 Web 不要同时跑大任务，否则 600s 预算可能被 CPU 竞争挤爆）。

## 4. 日常运维清单

- 每日/每次交付后：`scripts/precommit_check.py`；备份交付包；记录 crosscheck 概要；确认未跟踪文件不含客户数据。
- 每周：`git status`/日志审计；核对 `NEXT_ACTION.md`、`DECISIONS.md`、`PROGRESS.md` 与当前事实一致；清理 `/tmp` 临时文件。
- 发布前：全测（基础 unittest、pytest、smoke-sc-spatial）、两次干净克隆、`scripts/release_check.py`、`THIRD_PARTY_LICENSES.md` 更新、CHANGELOG。

## 5. 监控/日志

- 日志位置：项目 `run_manifest.json`（阶段耗时/状态）；web `<workspace>/runs/<id>/work/run.log` 与 `runs.json`；gate `<out>/<dataset>/run1/logs`、`gate_report.json`；crosscheck `verify_report.json`。
- 关键健康指标：gate 通过数/总数据集、REFUTED/PARTIAL 数、单次运行耗时/峰值 RSS、Web 任务失败率、磁盘剩余（≥20 GiB 停止新增长任务）。
- 不采集遥测、不外发日志；排障信息如需外发先脱敏（文件名、样本名、路径）。
