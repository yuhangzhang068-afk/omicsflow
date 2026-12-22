# 发布流程

OmicsFlow 是本地命令行工具，不发布到包索引；"发布"指在仓库里打一个可复现的版本标签。

## 版本号放在哪

| 位置 | 作用 |
| --- | --- |
| `omicsflow/__init__.py` 的 `__version__` | **唯一来源**。`pyproject.toml` 用 `dynamic = ["version"]` + `[tool.setuptools.dynamic] version = {attr = "omicsflow.__version__"}` 读取它 |
| `CHANGELOG.md` 的 `## [x.y.z] - YYYY-MM-DD` | 人看的变更记录；与代码一起提交 |
| 运行清单 `run_manifest.json`、`delivery.json`、`report.html` | 运行时从 `__version__` 自动写入，不手改 |

三者一致由 `scripts/release_check.py` 与 `tests/test_release.py` 核对（清单/交付包/报告三处版本号 == `__version__`）。

## 发版步骤

1. 更新 `CHANGELOG.md`：把 `## [Unreleased]` 的内容移到新的 `## [x.y.z] - YYYY-MM-DD` 小节下，新开一个空的 `[Unreleased]`。
2. 改 `omicsflow/__init__.py` 的 `__version__`（语义化版本：不兼容改主版本，新增功能改次版本，修 bug 改修订）。
3. 刷新可编辑安装的元数据：`uv pip install --no-deps -e .`（`scripts/bootstrap.sh` 也会做）。
4. 跑检查：`.venv/bin/python scripts/release_check.py`（版本格式、动态版本接线、CHANGELOG 有当前版本条目且排在最前、安装元数据一致）。
5. 跑门禁与全量单测：`git add -A && .venv/bin/python scripts/precommit_check.py && .venv/bin/python -m unittest discover -s tests`。
6. 提交，再打附注标签：`git tag -a vX.Y.Z -m "OmicsFlow X.Y.Z"`。
7. 推送提交与标签需要**用户明确批准**；未获批前只留在本地（禁止自行 push）。

## 回滚

- 未推送：`git tag -d vX.Y.Z` 即可。
- 已推送：不要改写历史，发布修补版本 `x.y.(z+1)` 并在 CHANGELOG 里写明。

## 不在发布范围内

- 不构建 `dist/` 轮子，不发布到 PyPI；使用者从仓库克隆后跑 `./scripts/bootstrap.sh`。
- 任何包含客户或课题真实数据的交付包、日志、报告都不得进仓库（硬规则 ①）。