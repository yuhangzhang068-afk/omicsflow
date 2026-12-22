# 独立红队评审简报（RED_TEAM_INDEPENDENT）

> 评审角色：挑剔的甲方 + 独立红队。时间盒 30 分钟。
> 评审时间：2026-12-18。评审对象：OmicsFlow T8 交付（Web 工作台 0.3.0、CLI、交付包、文档与截图）。
> 独立性声明：本简报只依据 Brief/DoD/UI 准则、仓库产物、截图与本机实跑探针；**未读取**任何 Agent 对话记录、`PROGRESS.md`、`.sessions/` 或内部自述汇报。结论由本次独立复核得出。

## 1. 范围与方法

### 1.1 输入材料（只信这些）
- 准则：`_briefs/omicsflow_T8_BRIEF.md`、`_briefs/00_LONGRUN_DOD_RULES.md`、`_briefs/01_UI_DOCTRINE_V2.md`
- 仓库：`docs/DELIVERY_LAYOUT.md`、`docs/FEATURE_MATRIX.md`、`docs/CLIENT_SCENARIOS.md`、`docs/CLIENT_PLAYBOOK.md`、`docs/REPORT_V2.md`、`docs/DELIVERY_BROWSER.md`、`docs/RED_TEAM.md`、`docs/DISCLAIMER.md`、`docs/PRICING_MODEL.md`、`docs/CLIENT_ONE_PAGER.md`、`docs/COMMERCIAL_BOUNDARY.md`、`docs/design/{RESEARCH,BRIEF,WIREFRAMES,TOKENS,ICONS,FEATURE_MATRIX,REVIEW,G3_HOMOGENEITY}.md`、`docs/screenshots/2026-12-18/`、`docs/design/CONTACT_SHEET.png`、`README*.md`、`CHANGELOG.md`、`THIRD_PARTY_LICENSES.md`、`demo_ready/` 交付包。
- 运行中工作台：`http://127.0.0.1:8791`（未重启、未 kill）。
- CLI：`PYTHONPATH=. .venv-sc/bin/python -m omicsflow ...`；未使用 Docker、未联网下载。

### 1.2 方法
1. 台账复核：从 `compat.json`、`FEATURE_MATRIX.md`、`crosscheck_six_modalities.json`、`client_scenarios_result.json` 与磁盘 `figures_manifest.json` **独立重算**计数，不引用自述汇总。
2. 甲方走查：按 10 问逐项找证据（图注/方法/数据文件/核对条/版本/路径/对照诚实度）。
3. 破坏性测试：CLI 9 例 + Web API 20 例，覆盖空输入、超大、错格式、并发、中止、重复运行、路径/注入、API 越界。探针脚本与原始响应存于 `.cache/redteam_independent/`（`api_results.json`、`api_probe2.json`、`api_probe3.json`、`cli_*.out/.err`、夹具 `*.tsv`）。
4. 未修改源码、未 git commit、未改动 `docs/design/`、未清空工作区；本轮新建的 Web 运行 ID 已在 §4 记录。

### 1.3 独立重算的数字台账

| 台账 | 文档声称 | 独立重算 / 磁盘实测 | 判定 |
|---|---|---|---|
| 诺禾对照计数（`omicsflow/web/compat.json`） | 有 32 / 部分 4 / 无 17 | 53 个条目：yes 32、partial 4、no 17 | ✅ 一致 |
| 工作台功能矩阵（`docs/FEATURE_MATRIX.md`） | 有 23 / 部分 1 / 无 6 | 30 行：有 23、部分 1、无 6 | ✅ 一致 |
| 六模态数值核对（`docs/crosscheck_six_modalities.json`） | 267/267 VERIFIED、0 REFUTED | 34+43+24+35+99+32 = 267；refuted 全 0 | ✅ 一致 |
| 三客户场景（`docs/client_scenarios_result.json`） | 16s 79 文件 34/34 / 21,180 CNY / 58.05 s；rnaseq 71 文件 24/24 / 2,220 / 56.23 s；scrna 100 文件 99/99 / 4,850 / 51.19 s | JSON 逐项复核一致 | ✅ 一致 |
| 磁盘图件（`demo_ready/*/delivery/figures_manifest.json`） | Provenio 基线 18/13/15/2；scrna 21；spatial 20 | amplicon 18、metabolomics 13、rnaseq 15、omt 2、scrna 21、spatial 20；manifest 引用 PNG 全部在位（双基目录复核） | ✅ 一致 |
| 版本号 | 应为 0.3.0 | `/api/health`、`omicsflow/__init__.py`、根 `gate_report.json/md` 均 0.3.0；**`client_scenarios_result.json` 仍盖 0.2.0** | ⚠️ 1 处陈旧 |
| 报价模型复算（`docs/CLIENT_ONE_PAGER.md` 表） | scrna 5900 / spatial 4500 / rnaseq 1740 = 12140 CNY；工时 13/18/5 = 36 h | 4500+350×4=5900；4500+0×4=4500；1500+60×4=1740；工时 10+0.75×4=13、10+2×4=18、4+0.25×4=5 | ✅ 自洽 |

## 2. 甲方 10 问逐条回答

### Q1. 能不能一眼看出专业？
**基本成立。** 证据：`docs/design/BRIEF.md` 视觉主张（期刊编辑部图版册）、`TOKENS.md` 纸底 `#f6f3ec`/墨色/朱红 `#8c2f1b` 单一强调色、36 个原创 SVG 图标（`docs/design/icons/`，≥24 达标）、自托管 OFL 字体（`web/src/assets/fonts/` 与 `web/dist/assets/*.woff2`，无外链字体）。截图 `docs/screenshots/2026-12-18/` 中向导/运行/图版墙/对照/设置五视图骨架不重复，未出现浏览器默认控件外观。G3 互检（`docs/design/G3_HOMOGENEITY.md`）判定与 Provenio/crosscheck 不可混淆。
**保留**：390px 下目录横条仍末端硬切（见 P2-6）；深色态图版白底框衔接属复核观察项（REVIEW.md P2-8）。

### Q2. 每个结论有没有依据（图注/方法/数据文件/核对条）？
**成立。** 证据：scrna 交付包 `demo_ready/scrna_pbmc3k/delivery/figures/figures_manifest.json` 21 条，每条含 `title_zh/title_en`、`caption_zh/caption_en`、`how_to_read_zh/how_to_read_en`、`file_png/path`；报告 `99.Report/report.html` 内嵌 21 幅 base64 图；`00.ReadMe.html` 清单快照内嵌真实 tsv/png。数值核对走 `claims_pack`，六模态 267/267 VERIFIED、0 REFUTED（`crosscheck_six_modalities.json`）。核对条为红绿灯 + 文字双编码（`TOKENS.md` §5、`REPORT_V2.md` §2.3）。
**保留**：Web 运行内不跑 R 参考对照时如实标注（`FEATURE_MATRIX.md` 行「参考实现一致度」）；scrna/spatial 独立 CLI 的 `engine_reference.json` 标 `not_run_in_cli`（`CLIENT_PLAYBOOK.md` §4.3）。

### Q3. 报价与交付范围是否自洽？
**自洽。** 报价表逐项复算无误（§1.3）；范围排除项在 `CLIENT_PLAYBOOK.md` §3、`DISCLAIMER.md` §3、`COMMERCIAL_BOUNDARY.md` §3 三处一致：不含 FASTQ 上游、测序/湿实验/耗材/税费/差旅、KEGG 内置、完整细胞通讯推断、无参考去卷积、Visium HD/Slide-seq、临床诊断。报价默认费率明确标注"示例费率、非市场定价"，可 `--rates-json` 覆盖。
**保留**：`PRICING_MODEL.md` §3 记录的 `sc_pbmc3k` 33.1 s/1405 MiB 与根 `gate_report.md` 当前快照（sp_dlpfc 42.62 s/1698.2 MiB）不是同一数据集，口径需在对外材料里区分清楚。

### Q4. 与诺禾对照是否诚实？
**诚实。** `docs/DELIVERY_LAYOUT.md` 对照表情逐项写"有/部分/无"与证据；17 项"无"在 E3 评估表逐条给原因/路线图（PICRUSt2 需独立环境、LEfSe/Network 不做、稀释曲线/NMDS/UPGMA/ANOSIM/MRPP/OPLS-DA 等延后 T9），未用假图占位。`FEATURE_MATRIX.md` 把 6 项"无"中 5 项明确归为产品边界（单机、无账号、无支付、无远程、无 App），1 项为路线图（基因级交互搜索）。
**保留**：旧 3 模态（16S/RNA-seq/代谢组）仍是旧骨架目录，未迁移到诺禾式编号目录（`DELIVERY_LAYOUT.md` §未完成与原因）；16S Web 内置示例图库 0 张（`CLIENT_ONE_PAGER.md` §本机 Web 工作台，已如实写"不写成有图"）。

### Q5. 商业边界是否写清？
**写清。** `DISCLAIMER.md`：非临床/诊断、不生成生物学结论、数值核对只验"报告数字=数据文件"、不证明方法或结论正确；`COMMERCIAL_BOUNDARY.md`：MIT 核心与收费服务界线、客户数据归属、GPL 依赖仅独立调用不拷代码；`CLIENT_PLAYBOOK.md` §1 列 D0 停止条件（外传真实数据、临床结论、未授权 KEGG、Docker/系统安装）。Web 仅绑定回环，`serve --host` 非回环被拒（`FEATURE_MATRIX.md` 行「互联网远程访问」）。
**保留**：免责声明本身标注"非法律意见、待作者/法务确认"（DISCLAIMER 首段、TODO 5.5 `[~]`），商业化签约前需法务过一遍。

### Q6. 报告 / 工作台 / 交付浏览器三者是否一致？
**基本一致。** 三者同源模板：`REPORT_V2.md` 规定封面计数/核对条/图版/解读留白/A4 打印；`DELIVERY_BROWSER.md` 规定 `00.ReadMe.html`/`result_tree.html` 同清单快照；`demo_ready/scrna_pbmc3k/delivery/` 根 `report.html` 与 `99.Report/report.html` 均内嵌 21 幅图，manifest 21 条一致。离线检查：`00.ReadMe.html` 无 `http://`/`https://`/`<script src`/`<link ` 外链；工作台 index 只加载本地 CSS/JS。
**保留**：`web/dist/assets/*.js` 内仍保留 Plotly/cartocdn/d3-format 等第三方帮助与默认 URL 字符串（非运行时外链）；本轮未在断网下复跑工作台，离线保证以交付包浏览器为准。

### Q7. 版本号是否一致（应为 0.3.0）？
**大体一致，1 处陈旧。** 服务 `/api/health` `version=0.3.0`；包 `__version__=0.3.0`；根 `gate_report.json/md` 0.3.0；`CHANGELOG.md` 最新条目 0.3.0。**问题**：`docs/client_scenarios_result.json` 顶层 `omicsflow_version` 仍为 `0.2.0`（P2）。

### Q8. 文档之间是否互相矛盾（数字、日期、路径、结论）？
**发现 4 处口径漂移（均 P2，无 P0/P1 结论冲突）：**
1. 日期：`compat.json` `updated=2026-12-17`、对照页显示"更新 2026-12-17"，而 `DELIVERY_LAYOUT.md` 标注 2026-12-18。
2. 耗时：`CLIENT_ONE_PAGER.md` 写 PBMC3k 子集 22.4 s；持久化 e2e 运行 `99babc0d` 为 77.3 s（21 图/91/91/98 文件一致）。
3. Gate 快照：根 `gate_report.json/md` 当前只含 `sp_dlpfc` 1 个数据集；"10/10 gate 通过"的其余 9 个证据散落在 `.cache/gate_sc_kang`、`gate_sc_pbmc3k`、`gate_sc_sim`、`gate_sp_all`、`gate_sp_final`、`gate_sp_sim` 与 `docs/GATE_REPORT.md`，单看根报告不可复核 10 个。
4. Manifest 路径约定：rnaseq 用裸文件名（相对 manifest 目录），其余五包用 `figures/` 前缀（相对 delivery 根）；通用阅读器需双基目录回退，已在交付包自有渲染器内处理。
未发现结论性互相否定（如一处写通过、另一处写失败）。

### Q9. 截图 / 文档是否泄露本机用户名 / 内网地址 / 绝对路径？
**未发现内网 IP 与用户名绝对路径入库。** 对 `docs/*.md`、`docs/*.json` 全量 grep：无 `用户主目录绝对路径`、无 `192.168.*`/`10.*`/`172.16-31.*` 内网地址。
**边界提示**：`/api/settings` 与 `/api/health` 回显 `repo_root`、`workspace`、`python_exe` 本机绝对路径（回环绑定，属产品边界，`RED_TEAM.md` 已说明）；`settings_390_light.png` 截图底部路径在视口边缘被截断但词内折行（P2-7）。对外演示前建议在设置页对主目录做缩写/掩码。

### Q10. 有没有假图 / 假数据 / 占位？
**未发现。** `demo_ready/` 共 99 个 PNG，无 <3 KB 的可疑占位图；六包 manifest 引用图全部在磁盘在位（§1.3）。报告/清单中的 tsv/png 为真实产物；crosscheck 主张包含 file_hash 核对。未检出空图、纯色板或素材站插画。

## 3. 破坏性测试结果

### 3.1 CLI 探针（`omicsflow amplicon ... --skip-da`，工作目录 `.cache/redteam_independent/out_*`）

| 用例 | 输入 | 观察到的退出码 / 响应摘要 | 可读报错 | 判定 |
|---|---|---|---|---|
| 空输入 0 字节表 | `empty.tsv` + 正常样本表 | RC=3；`E_AMPLICON_TABLE 物种计数表读取失败（空文件/格式损坏/编码错误）：No columns to parse from file` | 是，分级错误 + 建议 | ✅ 通过 |
| 仅表头 TSV | `header_only.tsv` | RC=3；`E_AMPLICON_TABLE 计数表总和为 0` | 是 | ✅ 通过 |
| 乱码二进制改名 .tsv | `binary.tsv`（0x00/01/FF/FE…） | RC=3；`'utf-8' codec can't decode byte 0xff … invalid start byte` | 是，底层异常被包装为分级错误 | ✅ 通过 |
| 列数不齐 | `ragged.tsv`（第 3 行 4 列） | RC=3；`Error tokenizing data. C error: Expected 3 fields in line 3, saw 4` | 是 | ✅ 通过 |
| 缺分组列 | 正常表 + `no_group_obs.tsv`（仅 sample） | RC=3；`E_AMPLICON_OBS 样本表至少要有 sample 与 group 两列` | 是 | ✅ 通过 |
| 重复样本 ID | `dup_table.tsv`（S1 重复列）+ `dup_obs.tsv` | RC=3；`dup_table.tsv 列名重复：S1` | 是 | ✅ 通过 |
| 负值 | `neg_table.tsv`（-3/-1） | RC=3；`E_AMPLICON_TABLE 计数表含负数` | 是 | ✅ 通过 |
| 非数值 | `nan_table.tsv`（foo/NaN/x） | RC=3；`计数表含非数值单元格：Unable to parse string 'foo' at position 0` | 是 | ✅ 通过 |
| 正常基线 | `ok_table.tsv` + `ok_obs.tsv` | RC=0；输出 W_NO_NEGATIVE_CONTROL / W_LOW_BIOMASS 警示后正常出目录 | 警示保留 | ✅ 通过 |

CLI 小结：9 例均非 0 退出、无 Traceback 直出、错误一行分级 + 建议；错误卫生与 `RED_TEAM.md` §1 记录一致。

### 3.2 Web API 探针（`http://127.0.0.1:8791`）

| 用例 | 输入 / 请求 | 状态码与响应摘要 | 可读报错 | 判定 |
|---|---|---|---|---|
| 空文件列表上传 | `POST /api/upload` `files=[]` | 422 FastAPI 默认 `Field required` | 一般（非分级中文） | ⚠️ P2-D7 |
| 0 字节文件 | `empty.tsv` | 200，`upload_id=5958c30d91, bytes=0`；detect `ok:false` 未识别 | 是 | ✅ 通过 |
| 仅表头 | `header_only.tsv` | 200，17 B；detect 拒绝 | 是 | ✅ 通过 |
| 二进制 junk | `binary.tsv` | 200，240 B；detect 未识别 | 是 | ✅ 通过 |
| 文件名含 `../` | `../../evil.tsv` | 200；落盘名收敛为 `evil.tsv`，位于 `uploads/<uid>/`，仓库外无逃逸文件 | 是 | ✅ 通过 |
| 绝对路径文件名 | `/tmp/abs_path.tsv` | 200；basename 收敛 `abs_path.tsv`，未写 `/tmp` | 是 | ✅ 通过 |
| `<script>` 文件名 | `<script>alert(1)</script>.tsv` | 200；清洗为 `script_.tsv` | 是 | ✅ 通过 |
| 怪字符 / 中文 | `样本 表 ①#%.tsv` | 200；中文保留、符号替换 `样本_表_.tsv` | 是 | ✅ 通过 |
| detect 缺 upload_id | `{"upload_id": null}` | 400 `缺少 upload_id` | 是 | ✅ 通过 |
| detect 路径穿越 id | `../../../etc/passwd` | 400 `非法 upload_id`（10 位 hex 白名单） | 是 | ✅ 通过 |
| detect 不存在 id | `deadbeef01` | 404 `上传目录不存在` | 是 | ✅ 通过 |
| 未知模态建运行 | `modality=quantum` | 400 `未知模态` | 是 | ✅ 通过 |
| 未知 source | `source=cloud` | 400 `未知 source` | 是 | ✅ 通过 |
| 运行缺 upload_id | `source=upload` 无 id | 400 `缺少 upload_id` | 是 | ✅ 通过 |
| 运行穿越 id | `upload_id=../../../x` | 400 `非法 upload_id` | 是 | ✅ 通过 |
| 运行不存在 id | `upload_id=deadbeef01` | 404 `上传目录不存在` | 是 | ✅ 通过 |
| 表格预览 limit 越界 | 负数 -5 / 0 / 5000 / 1e9 | 均 422（`ge=1, le=500` 校验拒绝） | 是 | ✅ 通过 |
| 并发 3 个内置 rnaseq | `3690f626`、`7d6f216f`、`972f64c2` | 单 worker 串行排队；终态全 `succeeded`，各 18 图、exit 0；`runs.json` 可解析，无 queued/running 残留 | 是 | ✅ 通过 |
| 中止 queued 运行 | `29c5609d` 提交后 1 s 内 cancel | cancel 回 `{"ok":true,"status":"cancelled"}`；终态 `cancelled`，`cancel_requested=true`，子进程未启动 | 是 | ✅ 通过 |
| 中止 running 运行 | `e6f1ed22` 提交后 0.5 s cancel | cancel 先回 `cancelled`；**终态被覆盖为 `failed`**，exit_code -9，`cancel_requested` 未持久化，错误尾巴为原始命令 + 部分日志 | 否（终态标签错误） | ❌ P1-D1 |
| 重复运行（同内置两次） | `fda81a40` | `succeeded`，18 图、exit 0，与并发批次图数一致；未覆盖坏包 | 是 | ✅ 通过 |
| 大表 5 万行 / 4.5 MB | `large_50k.tsv`（50,000 行 × 30 样本） | 上传 0.01 s 完成（整文件读入内存）；detect 因缺样本表 `ok:false`；建运行快速失败 `RuntimeError: RNA-seq 上传需要计数矩阵 TSV 与样本表 TSV`；无大小/内存闸 | 部分（缺上限保护） | ⚠️ P2-D6 |
| 文件穿越读取 | `../../../../etc/passwd`、`..%2f..%2fetc%2fpasswd`、`....//....//....//etc/passwd`、`nonexistent.tsv` | 均 404，未越权读取 | 是 | ✅ 通过 |

### 3.3 本轮新建的 Web 运行（未清理工作区，记录备查）

| run_id | 模态 | 终态 | 说明 |
|---|---|---|---|
| 3690f626 | rnaseq 内置 | succeeded | 并发批 1，18 图 |
| 7d6f216f | rnaseq 内置 | succeeded | 并发批 2，18 图 |
| 972f64c2 | rnaseq 内置 | succeeded | 并发批 3，18 图 |
| 29c5609d | rnaseq 内置 | cancelled | queued 取消，正常 |
| e6f1ed22 | rnaseq 内置 | failed（应为 cancelled） | **P1-D1** 证据 |
| fda81a40 | rnaseq 内置 | succeeded | 重复运行，18 图 |
| adf1081c | rnaseq 上传 | failed | 大表快速失败，可读错误 |
| df326d1c | rnaseq 内置 | succeeded | 脚本名注入探针；报告 HTML 无原始 `<script>` |

测试后 `runs.json` 可解析，`stuck=[]`（无残留 queued/running）；未删除任何既有运行记录。

## 4. 缺陷清单与复现步骤

### P0（阻断级）
**无。**

### P1

#### D1. 运行中取消的终态被覆盖为 `failed`（取消竞态残留）
- **现象**：对一个正在执行的运行调 `POST /api/runs/{id}/cancel`，接口先返回 `{"ok":true,"status":"cancelled"}`；但执行线程在子进程被终止（exit -9）后的 post-mortem 用 `status="failed"` 覆盖了 `cancelled`，`cancel_requested` 未持久化。历史列表里该运行显示为"失败"，错误尾巴是原始命令行 + 部分日志。
- **证据**：run `e6f1ed22`，`status=failed`、`exit_code=-9`、`error` 含 `$ …/python -m omicsflow demo --out …`；对比 queued 取消 `29c5609d` 终态 `cancelled`、`cancel_requested=true` 正常。代码位置：`omicsflow/web/app.py` `_exec_run` post-mortem（`rc != 0 → failed`）未检查取消标记；`cancel_run` 的存活进程分支未置 `cancel_requested`。
- **影响**：客户演示/交付时主动中止，记录却记为崩溃，易被误读为产品不稳；失败错误信息含本机绝对路径。
- **复现**：
  1. `curl -X POST http://127.0.0.1:8791/api/runs -H 'Content-Type: application/json' -d '{"modality":"rnaseq","source":"builtin","name":"rt_p1"}'` 取 `id`；
  2. 0.5–1 s 内 `curl -X POST http://127.0.0.1:8791/api/runs/<id>/cancel`；
  3. 轮询 `GET /api/runs/<id>`：观察终态为 `failed`（预期 `cancelled`），`exit_code=-9`。
- **建议修复**：post-mortem 前先读 `cancel_requested`/当前状态，取消态优先保留为 `cancelled`；存活进程分支同步置 `cancel_requested=True`；失败/中止错误尾巴做脱敏（不回显绝对路径与整行命令）。

### P2（不阻断，对外商业化前应收敛）

| 编号 | 发现 | 证据 | 建议 |
|---|---|---|---|
| D2 | `client_scenarios_result.json` 版本戳 0.2.0，与 0.3.0 不符 | 该 JSON 顶层 `omicsflow_version` | 重跑场景脚本或统一从 `__version__` 注入 |
| D3 | 日期不一致：compat.json/对照页 2026-12-17 vs DELIVERY_LAYOUT 2026-12-18 | `omicsflow/web/compat.json` `updated`；对照页"更新 2026-12-17" | 对齐日期戳，随数据刷新 |
| D4 | 报价/耗时漂移：one-pager 22.4 s vs 持久化 e2e 77.3 s | `CLIENT_ONE_PAGER.md` §本机 Web 工作台；run `99babc0d` 77.3 s | 以持久化运行记录为准更新文案，或标注两次运行口径 |
| D5 | Manifest 路径约定跨模态不一致（rnaseq 裸文件名 vs 其余 `figures/` 前缀） | 六包 `figures_manifest.json` 复核 | 统一为相对 delivery 根的路径，或渲染器双基目录回退加测试锁定 |
| D6 | 上传无总量/内存上限，整文件 `await f.read()` 入内存 | `app.py` `/api/upload`；50k 行/4.5MB 探针 | 加可配置大小闸（如 500 MB）与流式落盘；超限返回分级错误 |
| D7 | 空文件列表上传返回 FastAPI 默认 422（`Field required`），非分级中文 | API 探针 §3.2 | 包装为统一错误响应，给中文下一步提示 |
| D8 | 根 `gate_report.json/md` 快照仅 sp_dlpfc 1 个；"10/10"其余证据散落 `.cache/gate_*` 与 `docs/GATE_REPORT.md` | 根 gate_report summary；`.cache/gate_sc_kang` 等 | 根报告汇总全部 gate 数据集结论与指针，便于尽调复核 |
| D9 | G2 遗留 P2 仍开放：390 目录横条硬切、设置页路径词内折行、第 7 簇深色对比弱、窄视口/交互态静态不可验 | `docs/design/REVIEW.md` 复审 P2-6/7/9/10/11/12；截图 `gallery_390_light.png`、`settings_390_light.png` | 下一轮样式返修闭环；补全高/交互态截图复测 |
| D10 | `plotdata.html` 转义仅源码级复核，未用带 `<script>` 名的 scrna/spatial 运行端到端复验 | `app.py` `_interactive_html`：title `html.escape`，JSON `<>&` 转义；本轮 rnaseq 探针 plotdata 404 | 补一个带标记名的 scrna/spatial e2e 断言，确认标题与内嵌 JSON 均转义 |

## 5. 最会"出丑"的 3 个点

1. **主动中止却记成"失败"（P1-D1）**：售前演示时点了取消，历史列表显示 failed，错误尾巴还带着本机绝对路径——最容易被当成"产品一跑就崩"。这是本轮唯一建议在对外演示前先修的项。
2. **旧 3 模态缺口直观可见**：16S/RNA-seq/代谢组仍是旧骨架目录，17 项"无"（稀释曲线、NMDS、UPGMA、距离热图、ANOSIM/MRPP、OPLS-DA、LEfSe、PICRUSt2、Network 等）；16S Web 内置示例图库 0 张。对照页虽诚实列出，但客户若拿诺禾完整报告并排比较，缺口一目了然。
3. **尽调对数字时容易发现口径漂移**：一页纸 22.4 s vs 运行记录 77.3 s；场景 JSON 版本戳还停在 0.2.0；根 gate 报告只快照 1 个数据集。单看每处都不致命，但逐条核对时会削弱"工程严谨"的印象。

## 6. 结论

**有条件可交付（Conditionally shippable）。**

- **成立的部分**：核心分析链路（16S/RNA-seq/scrna/spatial/代谢组 CLI）、交付包结构、图版册主题、数值核对（267/267、0 REFUTED）、离线交付浏览器、报价模型与商业边界文档均有产物与实测证据支撑；独立复核的计数与磁盘图数一致；路径穿越、HTML 注入、越界参数、并发排队、queued 取消等探针通过。
- **交付前必须处理**：1 个 P1（D1 取消终态覆盖为 failed）——要么修复终态语义，要么在演示脚本里明确规避"运行中取消"动作并标注该限制。
- **商业化对外前建议收敛**：10 个 P2（版本/日期/耗时口径对齐、manifest 路径统一、上传大小闸、空上传错误包装、gate 报告汇总、G2 残留视觉项、plotdata 端到端断言）。
- **不阻断**：无 P0；未发现假图/假数据/占位；未发现内网地址或用户名绝对路径入库。

> 复核证据路径：`.cache/redteam_independent/api_results.json`、`api_probe2.json`、`api_probe3.json`、`cli_*.out/.err`；交付包 `demo_ready/`；截图 `docs/screenshots/2026-12-18/`；设计台账 `docs/design/`。
