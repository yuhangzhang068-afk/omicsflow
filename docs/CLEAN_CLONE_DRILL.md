# 干净克隆演练记录（两次，T8）

- 日期：2026-12-19
- 方法：`git clone` 当前已提交 HEAD 到全新目录 → 新建 `.venv`（Python 3.13）→ 按 `requirements.lock --require-hashes` 安装 → editable 安装 → `precommit_check` → 全量 `unittest discover -s tests`。
- 不在克隆内：`.cache/`、`demo_ready/`、未跟踪设计文件（均被 gitignore，因此只验证已提交产物）。

## 第 1 次

- 结果：**通过**；总耗时 520.33 s

| 步骤 | 退出码 | 耗时 (s) | 末尾输出 |
|---|---:|---:|---|
| git clone | 0 | 0.35 | `` |
| uv venv 3.13 | 0 | 0.01 | `Using CPython 3.13.9 interpreter at: /opt/anaconda3/bin/python3 / Creating virtual environment at: .venv / Activate with: source .venv/bin/activate` |
| install requirements.lock | 0 | 2.11 | ` + stdlib-list==0.12.0 /  + threadpoolctl==3.8.0 /  + typing-extensions==4.16.0 /  + typing-inspection==0.4.5 /  + tzdata==2026.6 /  + urllib3==2.8.0 /  + wrapt==2.5.2 /  + zarr==3.4.2` |
| editable install | 0 | 2.09 | `ng/omicsflow/.cache/clean_clone_drill/clone1 / Prepared 1 package in 133ms / Installed 1 package in 1ms /  + omicsflow==0.3.0 (from file://<repo>/.cache/clean_clone_drill/clone1)` |
| precommit_check | 0 | 0.84 | `precommit_check: ok` |
| unittest discover | 0 | 514.93 | `i SC, now using 400. / ....................sssssssssssss.......................................... / ---------------------------------------------------------------------- / Ran 439 tests in 482.518s /  / OK (skipped=20)` |

## 第 2 次

- 结果：**通过**；总耗时 530.5 s

| 步骤 | 退出码 | 耗时 (s) | 末尾输出 |
|---|---:|---:|---|
| git clone | 0 | 0.32 | `` |
| uv venv 3.13 | 0 | 0.04 | `Using CPython 3.13.9 interpreter at: /opt/anaconda3/bin/python3 / Creating virtual environment at: .venv / Activate with: source .venv/bin/activate` |
| install requirements.lock | 0 | 0.24 | ` + stdlib-list==0.12.0 /  + threadpoolctl==3.8.0 /  + typing-extensions==4.16.0 /  + typing-inspection==0.4.5 /  + tzdata==2026.6 /  + urllib3==2.8.0 /  + wrapt==2.5.2 /  + zarr==3.4.2` |
| editable install | 0 | 0.58 | `ng/omicsflow/.cache/clean_clone_drill/clone2 / Prepared 1 package in 122ms / Installed 1 package in 1ms /  + omicsflow==0.3.0 (from file://<repo>/.cache/clean_clone_drill/clone2)` |
| precommit_check | 0 | 0.79 | `precommit_check: ok` |
| unittest discover | 0 | 528.53 | `i SC, now using 400. / ....................sssssssssssss.......................................... / ---------------------------------------------------------------------- / Ran 439 tests in 490.657s /  / OK (skipped=20)` |

