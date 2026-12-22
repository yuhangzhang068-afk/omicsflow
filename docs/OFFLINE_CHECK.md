# 离线运行自检（OP 5.4）

## 方法

`omicsflow offline-check --out <目录>` 在一个临时目录写入 `sitecustomize.py`，把
`socket.socket.connect`、`connect_ex`、`socket.create_connection`、`socket.getaddrinfo`
全部替换为抛出 `NetworkBlocked` 的函数，并通过 `PYTHONPATH` 注入到子进程；然后在这个子进程里运行完整的
`omicsflow demo`（数据用已缓存/内置演示数据，不触发下载；`CROSSCHECK_DIR` 指向不存在路径，测的是可选步骤跳过路径；
仓库下若存在 `.cache/vendor/agent-crosscheck` 仍会本地运行它，它是纯标准库、不联网）。
同时做静态扫描：`omicsflow/*.py` 与 `scripts/*.py` 中是否出现网络相关导入
（`requests`、`urllib3`、`httpx`、`aiohttp`、`urllib.request`、`http.client`、`ftplib`）。

## 实测结果（2026-12-16，本机 macOS）

命令：`.venv/bin/python -m omicsflow offline-check --out docs`（原始 JSON 见 `docs/offline_check.json`）

- 结论：**PASS**（耗时约 11.4 秒；demo 退出码 0，生成 `report.html` 与 `report_en.html`）
- 子进程触发网络拦截：**否**
- 静态扫描：扫描 34 个文件，网络相关导入 1 处——`omicsflow/genesets.py: urllib.request`，
  只用于用户显式执行 `omicsflow genesets fetch`（按需下载 GO BP GMT），白名单外 0 处；demo/差异/富集/扩增子/代谢组默认路径不调用它。

## 限制（如实）

- 只拦截子进程树里 **Python** 的 socket 调用；不拦截外部二进制（如 `Rscript` 调用的 R 包）或操作系统级网络。
- demo 走 PyDESeq2/gseapy/matplotlib 等 Python 路径，不调用 R；扩增子/代谢组的 R 参考脚本仅用于基准对照，不在 demo 中运行。
- 这不是系统防火墙或网络命名空间，不能替代在真实断网机器（拔网线/关闭 Wi‑Fi）上复验。

## 数据销毁

结项后数据销毁记录模板：`.venv/bin/python -m omicsflow templates --kind destruction --project <项目> --out <目录>`
（已提交示例 `docs/templates/05_data_destruction_record.md`）。
