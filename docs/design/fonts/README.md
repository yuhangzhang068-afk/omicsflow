# OmicsFlow Web 工作台 · 字体与图标素材登记

> 日期：2026-12-18 · 子 Agent C · 依据 `01_UI_DOCTRINE_V2.md` §7：素材登记来源与许可证。

## 1. 字体（全部自托管，`web/src/fonts.css` 以 `@font-face` 声明，不请求任何外网 CDN）

来源：npm registry 的 `@fontsource/*` 包（`npm pack` 取得，缓存于 `.cache/fontpack/`）；全部为 SIL Open Font License 1.1（OFL-1.1）。
本机直连 `fonts.gstatic.com` / `github.com` 返回 000（被阻断），故走 npm registry。

| 字体 | 用途 / 字阶 | 许可证 | 文件（`web/src/assets/fonts/`） |
|---|---|---|---|
| Source Serif 4（wght 400–600 + italic） | 展示标题 / 大字号衬线（44/30/22px） | OFL-1.1 | `SourceSerif4-wght-normal.woff2`、`SourceSerif4-wght-italic.woff2` |
| Noto Serif SC 600 | 中文展示标题 | OFL-1.1 | `NotoSerifSC-600.woff2` |
| IBM Plex Sans 400/500/600 | 英文正文与界面标签 | OFL-1.1 | `IBMPlexSans-400/500/600.woff2` |
| Noto Sans SC 400/500 | 中文正文 | OFL-1.1 | `NotoSansSC-400/500.woff2` |
| IBM Plex Mono 400/500 | 等宽：路径、编号、日志、数字 | OFL-1.1 | `IBMPlexMono-400/500.woff2` |

### 文件清单与校验（共 10 个 woff2）

| 文件 | 字节 | SHA-256 前 16 位 |
|---|---|---|
| `IBMPlexMono-400.woff2` | 14648 | `sha256:7ced53420784c93c…` |
| `IBMPlexMono-500.woff2` | 14904 | `sha256:6e618344335cc436…` |
| `IBMPlexSans-400.woff2` | 22588 | `sha256:3b646991d30055a9…` |
| `IBMPlexSans-500.woff2` | 24184 | `sha256:0717336fb31fcdcd…` |
| `IBMPlexSans-600.woff2` | 24252 | `sha256:8960851d691c054e…` |
| `NotoSansSC-400.woff2` | 1142552 | `sha256:95e3633b6a98f764…` |
| `NotoSansSC-500.woff2` | 1159128 | `sha256:885f52ca6a25fddd…` |
| `NotoSerifSC-600.woff2` | 1529908 | `sha256:063c8eef776c5193…` |
| `SourceSerif4-wght-italic.woff2` | 51576 | `sha256:b4f56ddc9873487f…` |
| `SourceSerif4-wght-normal.woff2` | 50936 | `sha256:382475f38242c52d…` |

合计 4.03 MB。构建产物由 Vite 原样复制到 `web/dist/assets/`，页面运行期不依赖网络。

## 2. 图标（原创，无第三方许可）

- 实现：`web/src/icons.ts`（35 个原创 SVG 图标，24×24 网格 / 1.5px 描边 / `currentColor`）。
- 规格与清单：`docs/design/ICONS.md`。
- 导出素材：`docs/design/icons/<name>.svg`（35 个单图标）与 `docs/design/icons/icons-sprite.svg`（`<symbol id="of-<name>">` 雪碧图，由 `web/src/icons.ts` 机械导出，与实现同源）。
- 许可证：本项目原创，随仓库分发；未使用 Phosphor/Lucide/Tabler/Heroicons 等第三方图标集，无第三方图标许可。

## 3. 插画

- 无位图插画、无占位人像、无素材站通用插画；空态为 `emptyState()` 内 `image + folder` 线稿图标的组合（见 `ICONS.md`）。
