# G3 同质化互检（2026-12-18 · v3 复检）

> 依据 `01_UI_DOCTRINE_V2.md` §5 G3 与 §8：各产品首页拼成一张对照图（或直接并排 `LATEST_HOME_desktop.png`），盲评能否一眼区分；任意两个产品不可混淆。
> 本产品早期验收图：`docs/screenshots/LATEST_HOME_desktop.png`（1440×900）、`LATEST_HOME_mobile.png`（390×844）、`LATEST_CORE_desktop.png`（1440×900，图版墙）。
> 对照图：`docs/design/CONTACT_SHEET_COMPARE.jpg`（三张联系表纵向拼接）、`docs/design/CONTACT_SHEET.png`（本产品 9 页 × 三视口 × 深浅）。

## 0. v2 记录（保留）

只看 `CONTACT_SHEET_COMPARE.jpg` 的三段（不读标签、不读代码），能否在 3 秒内区分三者？
v2 结论：浅纸 + 衬线 + 朱红章（OmicsFlow）/ 深墨磷光（Provenio）/ 审校批注（crosscheck）三轴均不同，判定 PASS。
**但** crosscheck 同日改版到「冷灰台面 + 纯白校对单 + 朱红 `#C0321E`」，两者在「浅底 + 红色强调」上仍有可混淆的第一眼色调，故有本轮 v3 调整。

## 1. 本轮修改（v2 → v3，只动令牌与报头，不动版式）

| 项 | v2 | v3 | 效果 |
|---|---|---|---|
| 纸底 `--paper` | `#f6f3ec`（近白暖灰） | `#f0e6d2`（暖米纸；`--paper-2 #f4ecda`、`--paper-3 #fbf6e8`） | 与 crosscheck 冷灰台面 `#E9ECEF` 在色相与饱和度上直接分开 |
| 报头 `.masthead` | 与纸底同色，仅一条下划线 | **油墨报头**：`--masthead-bg #1b1913` 深底 + 浅字 `#f3ecdb`，品牌字斜体「Flow」暖橙 `#e58a6a`，本地徽记浅绿 `#8fd0b4` | 首屏顶部 74px 即一块深色带，与 crosscheck 浅底导航栏形成最强对比 |
| 页首明度次序 | 纸底 → 深字 → 朱红 | **深墨报头 → 暖米纸 → 朱红编号** | crosscheck 是「冷灰 + 白 + 黑 + 朱红」，明度次序相反 |

对比度：`scripts/design_contrast_check.py` 重跑全部 ≥ 4.5:1（最紧一组 4.83:1，见 `docs/design/CONTRAST.json`）；报头浅字对深底 ≥ 10:1。
截图：`tests/e2e/run_design_shots.mjs`（9 页 × 3 视口 × 深浅 = 54 张）、`run_design_shots_extra.mjs`（状态图）、`run_latest_shots.mjs`（3 张 `LATEST_*`）均以真实运行产物（`pbmc3k_subset_web_e2e`，21 图）重拍：1440 浅色 LCP 148 ms，无控制台错误、无横向溢出。

## 2. 结果

| 产品 | 一眼可见的独占特征（3 秒内） | 与另两者混淆风险 |
|---|---|---|
| **OmicsFlow**（本产品） | **深墨报头** + 暖米纸底 + 衬线大标题 + 朱红章色；编号目录树（01.RawData…99.Report）；Plate 印章 / 四行图注的图版册版式；直角 1px 细框、无圆角无投影 | **低** |
| **Provenio** | 深色石墨底 + 冷光青/蓝强调 + 溯源带 / 时间轴 | **低** |
| **agent-crosscheck** | 冷灰台面 `#E9ECEF` + 纯白校对单 + 粗黑无衬线标题（得意黑斜体）+ 朱红批注 `#C0321E` + 右栏判定印戳 + 深色终端块 | **低** |

## 3. 判定

- 底色：暖米纸（OmicsFlow）vs 冷灰台面 + 纯白单据（crosscheck）vs 深墨石墨（Provenio）；
- 页首：深墨报头（仅 OmicsFlow）vs 浅底导航（crosscheck）vs 深底贯穿（Provenio）；
- 字形骨架：衬线 + 三栏编辑部（OmicsFlow）vs 粗黑无衬线 + 居中 hero + 右栏单据（crosscheck）；
- 状态记号：章印 / 核对条（OmicsFlow）vs 四形状判定印戳（crosscheck）vs 发光徽标（Provenio）。
- 结论：**PASS（不可混淆）**。§8 要求的三张 `LATEST_*` 已就位于 `docs/screenshots/`，随首页/令牌提交刷新。

> 备注：`agent-crosscheck` 仓库里的 `docs/screenshots/2026-12-18/omicsflow-home-1440-light.png` 是 crosscheck 侧早先抓取的快照，
> 由 crosscheck 侧重拍即可对齐本产品 v3；本产品自己的对照以 `LATEST_HOME_desktop.png` 为准。

## 4. 作者裁定（2026-12-18）：期刊纸感优先，ET Lab 侧让位

- 裁定：**OmicsFlow 保留期刊纸感**（暖米纸 `#f0e6d2` + 油墨报头 + 衬线标题），本仓库不再为了"与别的产品拉开"而继续调色。
- 与 **ET Lab** 的色调差异**由 ET Lab 窗口调整**，不在本仓库处理；本文件 §2 表中「ET Lab（暖纸手账）」一行仅作历史记录。
- 对 crosscheck 的区分维持 v3 现状（深墨报头 vs 浅底导航、暖米纸 vs 冷灰台面、衬线 vs 粗黑无衬线），不再追加改动。
- 后续动作：本仓库只做"保持"——任何新的令牌改动若削弱纸感（更白、更冷、更扁平），按打回处理。
