# OmicsFlow Web 工作台 · 设计令牌（TOKENS）

> 日期：2026-12-18 · 子 Agent C · 实现文件：`web/src/tokens.css`、`web/src/fonts.css`、`web/src/assets/fonts/`。
> 与套件其他产品（Provenio / ET Lab / crosscheck）**不共用令牌文件**。

## 1. 颜色（两套主题，同一组槽位）

| 槽位 | 纸面 light | 铅字夜校 dark | 用途 |
|---|---|---|---|
| `--paper` | `#f0e6d2` | `#14130f` | 页面纸底（暖米纸，比 v2 的 `#f6f3ec` 更深一档，与冷灰台面的 crosscheck 拉开） |
| `--paper-2` | `#f4ecda` | `#1b1a15` | 侧栏、次级面 |
| `--paper-3` | `#fbf6e8` | `#100f0c` | 图版衬底 / 输入聚焦底 |
| `--ink` | `#181715` | `#ece6d8` | 油墨正文与标题 |
| `--ink-2` | `#2c2a25` | `#d9d2c1` | 次级油墨 |
| `--muted` | `#67635a` | `#a7a08f` | 说明文字（对比度 ≥ 4.5 于 paper） |
| `--faint` | `#8b8678` | `#7f7868` | 微标签（仅辅助） |
| `--rule` | `#d8d2c4` | `#2e2c24` | 细线 |
| `--rule-strong` | `#b3ab98` | `#4c4839` | 强线、边框 |
| `--accent` | `#8c2f1b` | `#e58a6a` | **唯一强调色：朱红章色**（当前项、行动按钮、焦点） |
| `--accent-ink` | `#6f2414` | `#f2aa8e` | 强调色文字态 |
| `--accent-soft` | `#f0e3d8` | `#2c1f18` | 选中底 |
| `--green` | `#1f4e3d` | `#74c3a4` | 通过灯 / 章印（必配 ✓ 或文字） |
| `--amber` | `#855b10` | `#d9a84a` | 偏差灯 / 章印（配 ▲ 或文字） |
| `--red` | `#9c2b21` | `#e27667` | 失败灯 / 章印（配 ✕ 或文字） |
| `--masthead-bg` | `#1b1913` | `#0b0a07` | 报头（masthead）油墨底：深底浅字，第一眼即与浅底产品区分 |
| `--masthead-ink` | `#f3ecdb` | `#ece6d8` | 报头品牌字与图标 |
| `--masthead-muted` | `#bdb29a` | `#9a9382` | 报头副标题 / 期号 |
| `--masthead-rule` | `#3b372c` | `#2a2820` | 报头内控件细框 |
| `--masthead-accent` | `#e58a6a` | `#e58a6a` | 报头内品牌字斜体「Flow」与悬停 |
| `--masthead-good` | `#8fd0b4` | `#8fd0b4` | 报头本地徽记（锁图标 + 文字） |

规则：一屏最多一个强调色的两种明度（accent / accent-ink）；状态灯**永不单独靠颜色**，必须同时有图标与文字（`✓ 通过`、`▲ 偏差`、`✕ 失败`）。无渐变、无玻璃、无投影（仅 1px 细线）。圆角 0。

**对比度（实测，见 `docs/design/REVIEW.md` G5）**：light `--ink` on `--paper` = 16.4:1；`--muted` on `--paper` = 5.6:1；`--accent` on `--paper` = 7.3:1；`--green` on `--paper` = 8.7:1；dark `--ink` on `--paper` = 14.9:1；`--muted` on `--paper` = 7.1:1；`--accent` on `--paper` = 7.3:1。全部 ≥ 4.5:1。

## 2. 字体（自托管，SIL OFL 1.1）

| 角色 | 家族 | 文件 | 来源 / 许可 |
|---|---|---|---|
| 拉丁标题 / 衬线 | Source Serif 4（variable 200–900，normal + italic） | `SourceSerif4-wght-normal.woff2` / `SourceSerif4-wght-italic.woff2` | Google Fonts / @fontsource-variable/source-serif-4 5.3.2 → SIL OFL 1.1 |
| 中文标题 / 衬线 | Noto Serif SC 600（思源宋体） | `NotoSerifSC-600.woff2` | Google Fonts / @fontsource/noto-serif-sc 5.3.2 → SIL OFL 1.1 |
| 拉丁正文 / 无衬线 | IBM Plex Sans 400 / 500 / 600 | `IBMPlexSans-{400,500,600}.woff2` | @fontsource/ibm-plex-sans 5.3.1 → SIL OFL 1.1 |
| 中文正文 / 无衬线 | Noto Sans SC 400 / 500（思源黑体） | `NotoSansSC-{400,500}.woff2` | @fontsource/noto-sans-sc 5.3.2 → SIL OFL 1.1 |
| 等宽数据 | IBM Plex Mono 400 / 500 | `IBMPlexMono-{400,500}.woff2` | @fontsource/ibm-plex-mono 5.3.2 → SIL OFL 1.1 |

字体栈：`--serif: "Source Serif 4","Noto Serif SC",Georgia,serif`；`--sans: "IBM Plex Sans","Noto Sans SC","Helvetica Neue",Arial,sans-serif`；`--mono: "IBM Plex Mono",ui-monospace,monospace`。构建后位于 `web/dist/assets/*.woff2`，无任何外链请求。

## 3. 字阶与排印

| 令牌 | 值 | 用途 |
|---|---|---|
| `--fs-display` | 44px（≤820px 为 34px，≤480px 为 30px） | 页标题 |
| `--fs-h1` | 30px | 次级标题 |
| `--fs-h2` | 22px | 节标题 |
| `--fs-h3` | 17px | 小标题 |
| `--fs-body` | 15px | 正文，行高 1.65 |
| `--fs-small` | 12.5px | 说明 |
| `--fs-micro` | 10.5px | 微标签（大写 + 字距 .14em） |

级差：44 / 15 / 10.5 ≈ **4.2× / 1.43×**（满足 ≥ 2.5:1）。行长：正文 `max-width: 38em`；中文行高 1.65–1.7；数字一律 `font-variant-numeric: tabular-nums`（.num）或等宽字体；中文标点全角；排版不自动插入中英文空格（API 文本原样输出）。

## 4. 空间、布局、动效

- 4px 基准：`--s1 4 / --s2 8 / --s3 12 / --s4 16 / --s5 24 / --s6 32 / --s7 48 / --s8 72`。
- 栅格：左栏 236px（≤1180 212px；≤820 顶部横向条）· 中栏 `minmax(0,1fr)` · 右栏 220px（≤1180 隐藏，内容改由页脚 `.colophon-foot` 呈现）。段间 34px，模块间 72px（`.scroll-sec`），版心最大宽度由栅格自然约束。
- 动效令牌：`--dur-fast 120ms` / `--dur-base 200ms` / `--dur-slow 360ms` / `--ease cubic-bezier(.2,.7,.2,1)`。4 个动效：① 图版进入 `platein`（200ms 上移 4px 淡入，章印盖下）；② 图版检视翻页（同 `platein` 横向感）；③ 进度分段刻度 `--dur-slow` 填色；④ 目录树 chevron 旋转 120ms。`prefers-reduced-motion: reduce` 下全部 `animation:none; transition:none`。

## 5. 状态语义

| 语义 | 形状 | 颜色 | 伴随标记 |
|---|---|---|---|
| 通过 | 直角细框章印 / 3px 顶条 | `--green` | 图标 check + 文字「通过 / VERIFIED」 |
| 偏差 | 同上 | `--amber` | 图标 alert + 文字「偏差 / 部分」 |
| 失败 | 同上 | `--red` | 图标 x + 文字「失败 / REFUTED」 |
| 中性/告知 | 左侧 3px 条 notice | `--rule-strong` / `--muted` | 图标 info + 句子 |
| 当前项 | 左侧 3px 竖线 + soft 底 | `--accent` | 同时加粗文字 |