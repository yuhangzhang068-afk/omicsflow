# omicsflow_plate 随仓库字体来源与许可证

图件主题 `omicsflow_plate` 的中英文字体随仓库分发在 `assets/fonts/`，供 matplotlib
（Python）与 R 绘图读取；两端通过 `docs/design/theme/omicsflow_plate.json` 登记同一组文件。
两款字体均为 **SIL Open Font License 1.1**，许可证全文随仓库：

| 用途 | 字体 | 仓库文件 | 来源 | 许可证 |
|---|---|---|---|---|
| 英文/数字（无衬线正文） | IBM Plex Sans（可变字重） | `assets/fonts/IBMPlexSans[wdth,wght].ttf` | google/fonts `ofl/ibmplexsans/IBMPlexSans[wdth,wght].ttf`（上游 IBM/plex） | SIL OFL 1.1，全文 `assets/fonts/IBMPlexSans-OFL.txt` |
| 中文（无衬线正文） | Noto Sans SC Regular | `assets/fonts/NotoSansSC-Regular.otf` | notofonts/noto-cjk `Sans/SubsetOTF/SC/NotoSansSC-Regular.otf`（上游 Adobe Source Han Sans） | SIL OFL 1.1，全文 `assets/fonts/NotoSansSC-OFL.txt` |

## 说明

- 字体以原始未改名字形随仓库分发（OFL 允许）；未内置 Bold 字重，matplotlib 在
  需要加粗时回退到 Regular 字形。
- 字体族名在主题 JSON `fonts.latin.family` / `fonts.cjk.family` 登记；fallback 链见
  `fonts.fallback_chain`。
- 若某款字体文件缺失，Python 侧 `omicsflow/theme.py` 会跳过注册并沿 fallback 链
  使用系统字体，不抛致命错误。
