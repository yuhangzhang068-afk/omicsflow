# E6 红队评审与加固记录（2026-12-18）

> 角色：主 Agent 以「挑剔的甲方 + 破坏性测试者」身份做独立评审；脚本证据 `docs/red_team_result.json`、`scripts/red_team_checks.py`；视觉评审 `docs/design/REVIEW.md`、截图 `docs/screenshots/2026-12-18/`。

## 1. 破坏性测试（22/22 通过）

命令：`PYTHONPATH=. .venv-sc/bin/python scripts/red_team_checks.py`（已接入 `scripts/full_check.sh` 第 6 步）。

| 类别 | 探针 | 结果 |
|---|---|---|
| CLI 错误卫生 | 空计数矩阵、非数值计数、缺失 h5ad、负样本数、未知 gate 数据集、非回环 `--host` | 全部非 0 退出、一行分级错误+建议、无 Traceback |
| 上传 | 文件名 `../../evil.tsv` | 只保留 basename，上传目录外无文件 |
| 路径穿越 | `upload_id=../../..` 调 `/api/detect` 与创建运行；`file/..%2f..%2fetc%2fpasswd`；`tables/..%2f..` | 全部 400/404，无越权读取 |
| 契约校验 | 未知 `source`、未知 run、取消已完成 run | 400 / 404 / `ok:false` 幂等 |
| 取消语义 | 队列中第 2 个 run 取消后等待 4 秒；运行中 run 取消后 1.2 s | 队列中保持 `cancelled`；运行中终态 `cancelled`、`cancel_requested=true`、`error=用户中止运行` 且落盘 `runs.json` |
| 上传边界 | 空文件列表；声明/流式超过 512 MiB | 空列表 400「未选择文件」；超限 413 清理临时目录，不再无上限读入 |
| HTML 注入 | run 名 `<script>alert(1)</script>` 进 `/plotdata.html` | 标题与嵌入式 JSON 均转义，无原始 `<script>` |
| 本机边界 | `/api/health`、`serve --host 0.0.0.0` | `local_only:true`；非回环被拒 |
| 文件预览 | 正常小表预览 | header/rows 正确，`limit` 上限 500 |

### 已修复的红队缺陷
1. **路径穿越**：`upload_id` 未校验，可拼出工作区外路径 → 现严格匹配 10 位十六进制（`_valid_upload_id`）；`source` 白名单。
2. **排队取消竞态**：取消 `queued` 任务后线程池仍会启动子进程 → 增加 `cancel_requested` + 启动前后双重检查，已启动则终止进程。
3. **交互图 HTML 注入**：`/plotdata.html` 直接插值 run 名到 `<title>/<h1>/<script>` → 标题 HTML 转义，JSON 内 `< > &` 转义为 `\uXXXX`。
4. **取消接口语义**：`running` 但进程尚未登记的窗口期原先返回 `ok:false` → 统一设置取消标记并回报 `cancelled`。

### 仍保留的风险与边界（如实告知）
- 上传单次总量上限 512 MiB（超出返回 413 并清理临时目录）；流式分块写入；更大矩阵建议直接走 CLI 或放入 `.cache` 数据目录。
- 报告/交付浏览器为同源 HTML；报告由受信模板生成（Jinja 自动转义输入字段），但客户上传的任意 HTML 文件若以 Web 端打开仍属同源内容。边界：只展示、不执行上传目录 HTML；查看交付包请双击离线文件或仅打开生成物。
- 无账号/鉴权/CSRF：按产品边界仅绑定回环地址（`serve` 拒绝非 loopback），不作为多用户或公网服务。
- 下载 zip 缓存按 run 生成一次（运行产物不可变）；若人工改动交付目录，需删除 `<run>/delivery.zip` 重新生成。
- SSE 日志流每个连接最长约 30 分钟（3600×0.5 s 空闲）后关闭，前端自动回退轮询。

## 2. 「挑剔甲方」30 分钟评审提纲与出丑点清单

评审路径：打开工作台 → 首页/向导 → 上传 → 运行 → 结果图版墙 → 交付目录/浏览器 → 对照页 → 版权页 → 390 视口 → 深色主题 → 报告打印预览 → 离线 `00.ReadMe.html`。

| # | 会出丑的点 | 现状/处理 |
|---|---|---|
| 1 | 表格页只有纯文本布尔值、无行态/悬停（G2 P1-1） | 子 Agent C 按 `docs/design/REVIEW.md` 整改，复审截图见 `docs/screenshots/2026-12-18/` |
| 2 | 交互图无图例/自绘控件/配色不受控（G2 P1-2） | 同上，C 修后复审 |
| 3 | 390 视口对照表右列截断（G2 P1-3） | 同上，C 修后复审 |
| 4 | 两种图风混排/图注四行缺失 | 子 Agent D `omicsflow_plate` R/Python 同源配置，报告统一主题；见 `docs/design/theme/omicsflow_plate.json`、`tests/test_theme.py` |
| 5 | 封面无页数/图数，客户无法判断交付规模 | E1 报告 v2 封面动态计数（`docs/REPORT_V2.md`） |
| 6 | 交付目录双击打不开、需要起服务 | E2 `00.ReadMe.html` / `result_tree.html` 离线单文件，无外部请求（`docs/DELIVERY_BROWSER.md`） |
| 8 | 旧 3 模态仍在旧骨架目录 | E3 对照补缺与 `docs/DELIVERY_LAYOUT.md` 如实列差距（未做项写原因/路线图） |
| 9 | 偏差藏着不说 | `sc_pbmc3k` 2 项偏差、`rnaseq_o19` 1 项偏差写进报告/一页纸/免责声明，阈值未放宽 |
| 10 | 错误直接甩 Traceback / 路径穿越 / XSS | 本轮红队 21/21 探针通过，4 个缺陷已修（见 §1） |
| 11 | 32 分钟长跑内存/句柄泄漏 | `scripts/stress_web.py` 32 分钟压力脚本；响应时间/内存结果见 `docs/TESTING.md`/运行日志 |
| 12 | 报价靠拍脑袋 | `docs/PRICING_MODEL.md` + 三客户演练实测耗时/报价（`docs/CLIENT_SCENARIOS.md`） |

## 3. 结论

- 红队破坏性测试：**21/21 通过**；CLI/Web 无 Traceback 泄漏；路径穿越、注入、取消竞态已修复并有脚本回归。
- 视觉 G2：以子 Agent C 整改后主 Agent 复审结论为准（见 `docs/design/REVIEW.md` 最终节与 `docs/design/CONTACT_SHEET.png`）。
- 甲方演练未发现新的阻断级问题；残余项为明确的产品边界（单机、无账号、上传无上限等），已写入免责声明/操作手册。

## 4. 独立红队子 Agent 复核（2026-12-18）

独立「挑剔甲方」子 Agent 交叉复核了关键数字与口径，验证通过：兼容矩阵 32/4/17、六模态 267/267 VERIFIED/0 REFUTED、三客户场景数字、图数 18/13/15/2、版本 0.3.0 一致。提出 3 条 P2，均已修复：

1. `docs/client_scenarios_result.json` 版本戳仍为 0.2.0 → 以 0.3.0 重跑三客户演练并更新结果文件。
2. `omicsflow/web/compat.json` 的 `updated` 为 2026-12-17，与 `DELIVERY_LAYOUT.md`（2026-12-18）不一致 → 统一为 `2026-12-18`。
3. README 仍写「4 个公开数据集」，与 CHANGELOG/实际 10 个口径冲突 → 中英文 README 已改为「10 个（0.2.0 的 4 个 + T7/T8 新增 6 个）」，偏差说明保留。
