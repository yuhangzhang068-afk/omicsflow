# 测试与验收指南（TESTING）

## 1. 测试金字塔

| 层 | 命令 | 覆盖 | 最近实测 |
|---|---|---|---|
| 单元测试（基础） | `PYTHONPATH=. .venv/bin/python -m unittest discover -s tests` | CLI、校验、QC、PyDESeq2、富集、交付、报告、Web API、gate 注册表与评分 | 全量 312+ tests（含 skips；T8 后另跑） |
| 单元/合同（scRNA/空间） | `PYTHONPATH=. .venv-sc/bin/python -m pytest tests/test_scrna.py tests/test_scrna_delivery.py -q` | scrna/spatial 模块、交付目录、报告、crosscheck 字段、路径安全 | T8 后复测 |
| 冒烟（合成小数据） | `PYTHONPATH=. .venv-sc/bin/python tests/smoke_sc_spatial.py` | scrna 300 细胞 + spatial 144 spot 全流程，交付骨架/图/报告/MD5 | 本地 ~31 s + ~41 s；CI `smoke-sc-spatial` job |
| 端到端（Web/Playwright） | `cd tests/e2e && node run_e2e.mjs`（需要本机 Chrome 与已启动服务/脚本自启） | 上传→检测→运行→结果→下载→报告/兼容页 | `docs/WEB_E2E_REPORT.json` |
| 三客户场景 | `PYTHONPATH=. .venv-sc/bin/python scripts/gate/client_scenarios.py` | 16S / RNA-seq / scRNA 客户文件→交付→一页纸→报价 | `docs/client_scenarios_result.json` |
| 跨产品核对 | `PYTHONPATH=. .venv-sc/bin/python scripts/gate/crosscheck_six_modalities.py` | 6 模态 delivery pack → crosscheck verify | `docs/crosscheck_six_modalities.json`（267/267） |
| 备份恢复 | `python3 scripts/backup_restore_drill.py` | tar 备份/解包/逐文件 sha256/MD5/crosscheck | `docs/BACKUP_RESTORE_DRILL.md` |
| 红队/压力 | 见 `docs/RED_TEAM.md` 与 `scripts/stress_web.py` | 30 分钟任务、并发/中止/重复/空输入/坏路径、≥30 分钟压测 RSS | T8 E6 记录 |
| 一键本机 CI | `./scripts/full_check.sh [--with-smoke] [--with-web-build]` | precommit + release + unittest + pytest (+smoke/web) | T8 记录 |

## 2. 覆盖率与阈值

基础测试要求全部通过（允许因缺少 R/scanpy/Chrome 的显式 skip，skip 原因必须清晰）。当前未设定硬性行覆盖率门槛；由测试金字塔、合同测试、端到端与 gate 四关联合保证。新增模块必须附带单元测试并在本文件更新实测结果。

## 3. 验收命令（DoD 对应）

```bash
# 1) 本机 CI（基础环境）
./scripts/full_check.sh

# 2) 全量（含 scRNA/spatial 冒烟与前端构建）
./scripts/full_check.sh --with-smoke --with-web-build

# 3) 干净克隆计时（两次）
python3 scripts/clean_clone_drill.py

# 4) 跨产品
PYTHONPATH=. .venv-sc/bin/python scripts/gate/crosscheck_six_modalities.py
(cd ../provenio && .venv/bin/python -m pytest tests/contract/test_omicsflow_adapter.py tests/contract/test_omicsflow_gate.py tests/contract/test_zero_write.py tests/contract/test_mcp_stdio.py tests/unit/test_s6_e0.py -q)

# 5) 备份恢复 + 配额/许可证审计
python3 scripts/backup_restore_drill.py
python3 scripts/precommit_check.py
```

## 4. CI 对应关系

`.github/workflows/ci.yml`：`test`（Python 3.12/3.13，precommit、golden、unittest、demo 24/24 self-check）；`smoke-sc-spatial`（合成 scrna/spatial）；`web-build`（Node 22 `npm ci && npm run build`）。本机可用 `./scripts/full_check.sh` 模拟；CI 固定 agent-crosscheck commit `e1e451b869d63faad517c986ae5aad5c6477eeb7`。

## 5. 数据与清理

- 测试只使用仓库内 fixture、合成数据或公开已下载数据（`.cache/`）；不读取课题组/客户真实数据，不上传。
- 每轮测试后清理 `/tmp` 临时文件与 `tests/e2e/download_*.zip`；`tests/e2e/screenshots/`、`web/node_modules`、`demo_ready/`、`.cache/` 已 gitignore。
