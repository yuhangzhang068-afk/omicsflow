# 贡献指南（CONTRIBUTING）

## 1. 本地开发环境

```bash
git clone <repo> && cd omicsflow
./scripts/bootstrap.sh                 # 基础环境 .venv + 本地 .Rlibrary
uv venv --python 3.12 .venv-sc
uv pip install --python .venv-sc/bin/python -r requirements-sc.lock
uv pip install --python .venv-sc/bin/python --no-deps -e '.[sc,spatial,web]'
(cd web && npm ci && npm run build)
```

运行入口统一用 `PYTHONPATH=. .venv-sc/bin/python -m omicsflow ...`；基础测试用 `.venv/bin/python -m unittest discover -s tests`；scRNA/空间测试用 `.venv-sc/bin/python -m pytest tests/test_scrna.py tests/test_scrna_delivery.py -q`。

## 2. 提交与分支

- 不推送远端；本地 commit message 使用 `type(scope): 摘要（T8/子 Agent X）`，禁止在提交信息里写真实姓名/邮箱/绝对路径。
- 提交前必须：`python3 scripts/precommit_check.py`（禁止绝对 home 路径、真实邮箱、token、>2MB 文件）。
- 生成的缓存/截图/zip 放 `.cache/` 或 gitignored 目录；不要提交 `.venv*`、`node_modules`、`demo_ready/`。
- 修改行为必须同时更新测试与文档（规则/阈值变化写 `docs/` 并说明预登记影响）。

## 3. 代码约定

- Python 3.12+，类型提示在公共函数上；不用全局状态；路径处理用 `pathlib.Path`；CLI 通过 `omicsflow.cli` 暴露。
- 新分析错误使用 `omicsflow/errors.py` 的编码错误（`E_*`/`W_*`）并给可操作 `hint`；一次报告尽可能多的输入问题。
- 报告数字都必须可被 claims/crosscheck 核对：写报告时同步生成主张（`claims_pack.py` / 模态 crosscheck 生成器），不要手写不可追溯的统计数字。
- 图件：统一使用 `omicsflow_plate` 主题（见 `docs/design/TOKENS.md` 与 `scripts/theme/`），每图必须有 `id,path,file_png,file_pdf,title_zh,title_en,caption_zh,caption_en,how_to_read_zh,how_to_read_en`，不得混用两种图风。
- 前端：原生 TS+Vite，禁止框架/组件库；原生控件按 `docs/design/WIREFRAMES.md` 重绘；图标只来自 `docs/design/icons/`；新增颜色/动效先改 tokens；`prefers-reduced-motion` 必须生效。
- 依赖：新增 Python 包要进 `requirements*.lock` 与 `THIRD_PARTY_LICENSES.md`；GPL/AGPL 只能运行时调用，不复制源码；新下载公共数据要登记 `docs/DATASET_PROVENANCE.md`（URL/许可/sha256/日期）。

## 4. 测试金字塔

- 单元测试：`tests/test_*.py`（无外部数据依赖优先；需要 R/scanpy 的用 skip 条件）。
- 合同测试：`tests/test_scrna_delivery.py`、`tests/test_gate.py`、Provenio `tests/contract/test_omicsflow*.py`。
- 冒烟：`tests/smoke_sc_spatial.py`（合成小数据，CI `smoke-sc-spatial` job）。
- 端到端：`tests/e2e/run_e2e.mjs`（Web，本机 Chrome）；`scripts/gate/client_scenarios.py`（三客户端场景）。
- 全量验证：`scripts/full_check.sh`（见 `docs/TESTING.md`），包括 precommit、基础单测、pytest、前端构建、gate 摘要。

## 5. 提交评审

- 每个改变用户可见行为/阈值的改动要在 `CHANGELOG.md` 与 `DECISIONS.md` 记录（发现/证据/修复 commit）。
- 红队由非作者角色扮演挑剔甲方，只读 Brief/DoD/产物与截图；30 分钟内走完主任务；发现 P0/P1 未修不得关闭 Epic。
- 不修改预登记阈值来“过 gate”；偏差写入 `docs/GATE_REPORT.md` / `gate_report.json`。
