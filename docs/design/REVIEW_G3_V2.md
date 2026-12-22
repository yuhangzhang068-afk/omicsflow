# G3-V2 独立评审待评材料（V2 Epic J 视觉与 UI 身份）

日期：2026-12-19  
状态：**待独立评审**。本记录只提供证据、路径、已修项与未验证项；**不宣称通过 G3-V2 或 G2 盲评**，评分与通过与否留给主 Agent 另派的独立评审子 Agent（只看截图）。

## 1. 最新截图与构建

构建：`cd web && npm run build` 通过（`tsc --noEmit` + Vite build）。  
本地服务：`http://127.0.0.1:8791`（workspace `.cache/web_workbench_showcase`）。

| 类别 | 路径 | 数量/说明 |
|---|---|---|
| 工作台标准截图（1440/1024/390 × light/dark） | `docs/screenshots/2026-12-18/` | 54 张；`shots_report.json` 记录 `overflow_x: []`、`errors: []` |
| 工作台补充截图（V2 推断/交付清单/确认页） | `docs/screenshots/2026-12-18/wizard_design_1440_light.png`、`wizard_design_390_light.png`、`wizard_delivery_plan_1440_light.png`、`wizard_delivery_plan_390_light.png`、`wizard_confirm_1440_light.png` | 5 张；`shots_extra_report.json` 中 `errors: []`、`design_390_overflow: false` |
| 早期验收 LATEST | `docs/screenshots/LATEST_HOME_desktop.png`、`LATEST_HOME_mobile.png`、`LATEST_CORE_desktop.png` | 3 张；`overflow_x: false`、`errors: []` |
| 图版接触表 | `docs/design/CONTACT_SHEET.png`、`docs/design/CONTACT_SHEET_MODALITIES.png` | 由现有脚本重生成 |
| 模态报告 6 张 | `docs/screenshots/2026-12-18/modality_{scrna,spatial,rnaseq,amplicon,metabolomics,multi_omics}_1440_light.png` | `modality_shots_report.json`：`errors: []`；scrna 报告页 `overflow_x: true`（后端报告产物，见遗留） |
| G3-V2 遮 logo 并排对比 | `docs/screenshots/g3_v2/` | 见第 4 节 |

截图复现命令（服务已启动时）：

```bash
node tests/e2e/run_design_shots.mjs
node tests/e2e/run_design_shots_extra.mjs
node tests/e2e/run_latest_shots.mjs
node tests/e2e/run_modality_shots.mjs
.venv-sc/bin/python scripts/design_contact_sheet.py
.venv-sc/bin/python scripts/design_modality_sheet.py
```

## 2. 已修项（代码与截图证据）

### V2 身份与一键交付体验
- 首屏/向导文案从展示品转为交付引擎：masthead tagline 改为「公开数据集下游分析交付引擎 / Downstream delivery engine for public datasets」；向导标题改为「新建交付 / New delivery」，lede 说明一次走完自动检测、设计推断、交付清单与运行；导航首项同步为「新建交付」。
- 左侧交付目录在向导态显示「预生成编号目录」树（按模态列出 01–99 编号目录），运行后切换为可点击结果目录树；结果页仍以图版墙为主角。
- section 04 新增「本次交付内容 / NUMBERED ARCHIVE」清单：按模态列出编号目录与分析项、预计耗时/内存，以及默认启用深度分析族（质控/差异、GO 三分类 + Reactome + WikiPathways + Hallmark 富集、WGCNA、通路活性、TF 活性、免疫、临床、机器学习、整合）与「KEGG/CIBERSORT 默认关闭」说明。
- 新增「自动设计推断确认」区块（section 03）：基于 `/api/detect` 返回的列名与内置示例预设做前端启发式推断，显示分组列/样本列/批次列/参考-目标水平/对比列表及逐项推断依据；明确提示「仅启发式推断，尚未校验真实数据」。支持「应用推断到参数」「修改参数」「确认设计」；参数区已有对应字段可改，改动会重置确认状态。
- 新增「预览确认页」对话框：汇总设计、来源、推断依据提示、编号目录、深度分析族开关状态、预计耗时/内存；可返回修改或确认并生成全套交付。主按钮保持「生成全套交付 / Generate full delivery」并保留耗时预估（同时显示在交付清单头）。
- 中英双语、暗色切换保留；新增面板在 390 宽与英文暗色下已检查无横向溢出（补充截图与手工 DOM 检查）。

### 03b 遗留 P1/P2
- **run 页阶段文案**：表头改为「当前步骤 4/5」，进度文案由当前激活阶段推导为「正在执行 04 · 图表与报告」，阶段列表去掉重复的 `[x/y]` 前缀；`shots_report.json` 的 `run_step_matches_active.ok=true`（idx 4，name 图表与报告）。
- **向导模块卡不中断 RNA-seq**：对 `RNA-seq` / `CIBERSORT` 包 `nowrap` span；`wizard_title_nowrap: "nowrap"`，1440/1024/390 截图均不再在连字符处断词。
- **390 表格横滑提示**：提示移到表工具条与表格之间（`.scroll-hint` 仅在实际横向溢出时显示），避免落在首屏折叠线以下或被表格遮挡；`tables_390_hint.ok=true`（hint bottom 722 ≤ tableTop 727，viewportH 844）。
- **PLATE 角标**：图版墙与归档页 PLATE 文案位于图下；`gallery_{1440,1024,390}_plate_below_image.ok=true`，截图 `gallery_*` / `archive_*` 确认未压住图内标题。

## 3. 验证结果

- `shots_report.json`：54 张，`overflow_x: []`，`errors: []`；`tables_390_hint.ok=true`；`run_step_matches_active.ok=true`；三档宽度 `gallery_*_plate_below_image.ok=true`；`wizard_title_nowrap="nowrap"`。
- `shots_extra_report.json`：`errors: []`、`design_inference.overflowX=false`、`design_390_overflow=false`；交付清单 7 目录、默认启用 9 项、默认关闭 2 项；确认对话框 9 行摘要 + 7 目录。
- `latest_shots_report.json`：`overflow_x: false`、`errors: []`。
- `modality_shots_report.json`：`errors: []`；6 张中 scrna 报告页 `overflow_x: true`，其余 false。

## 4. G3-V2 盲评材料（`docs/screenshots/g3_v2/`）

并排图只做两件事：**只遮盖产品 logo 区域**（用邻近背景色填充矩形）、把原图并排拼版；截图内其余内容未改动、未添加任何说明文字或水印。参考截图取自本机既有仓库资产（未下载、未注册新服务）。

| 文件 | 内容 | 尺寸 |
|---|---|---|
| `blind_pair_01.png` | 左：工作台；右：Provenio｜各 1440×900，间隙 12px | 2892×900 |
| `blind_pair_02.png` | 左：工作台；右：agent-crosscheck｜各 1440×900，间隙 12px | 2892×900 |
| `blind_pair_03.png` | 左：工作台；右：ET Lab｜各 1440×900，间隙 12px | 2892×900 |
| `blind_quad_01.png` | 2×2：左上工作台 / 右上 Provenio / 左下 agent-crosscheck / 右下 ET Lab | 2892×1812 |
| `masked_*.png` | 单张遮 logo 图（便于核对遮罩范围） | 1440×900 |

来源与处理：
- 工作台：`docs/screenshots/LATEST_HOME_desktop.png`（本次重拍，1440×900）；遮罩矩形 `(28,12)-(200,48)`，填充 masthead 背景 `#1b1913`。
- Provenio：`../provenio/docs/screenshots/s6/01_home_trace_desktop-light.png`（commit `9d8445d`，1440×1000）；遮罩 `(8,8)-(103,36)` 填充 `#14201d`，随后截取顶部 1440×900 视口。
- agent-crosscheck：`../agent-crosscheck/docs/screenshots/LATEST_HOME_desktop.png`（commit `c36ac92`，1440×900）；遮罩 `(150,16)-(316,40)` 填充 `#ffffff`。
- ET Lab：`../et-lab/docs/screenshots/LATEST_HOME_desktop.png`（commit `53f29ad`，2880×1800）；遮罩 `(60,38)-(164,80)` 填充 `#edf2ef`，再等比缩放至 1440×900。
- 仓库内原有 `docs/design/CONTACT_SHEET_COMPARE.jpg` 为旧版（12-18 01:28），未用于本次 V2 对照。
- 说明：按要求**仅遮 logo**，参考图正文/眉题中仍可能保留产品名文字；盲评时以版式、信息层级、视觉身份为准，不把实现者自述混入图片。是否可区分：并排观看时四者的底色、顶栏与版式差异目视可辨；达标评分与 PASS/FAIL 留待独立评审给出。

## 5. 未验证项与遗留问题

1. **独立盲评未进行**：本记录不给出 G3-V2/G2 通过结论，由独立评审子 Agent 基于上述截图打分。
2. **RNA-seq 模态报告模板细节**：`modality_rnaseq_1440_light.png` 中报告仍为后端 gate 报告模板（目录下划线、单语标题、与其它模态的卡片/流程细节仍有变体）。该项属于 Python/omicsflow 报告生成侧，按本次只允许改 `web/src` 等前端与截图产物的范围**未修改**。
3. **scRNA 模态报告横向溢出**：`modality_shots_report.json` 中 scrna 报告页 `overflow_x: true`（后端生成的独立报告 HTML 产物），非工作台页面；按范围未修改后端报告。
4. **推断安全边界**：前端推断仅读取 `/api/detect` 返回的列名/表头，不读取单元格取值；参考/目标水平为列名约定或内置示例预设（低置信），界面已明示「尚未校验真实数据」。RNA-seq 上传由后端 `project init` 从样本表自动识别设计，前端参数区修改会随 `options` 提交，但当前后端是否采用以样本表为准（界面已在参数区提示）；这一点未做真实运行数值级验证。
5. **真实上传实跑**：本轮只对 amplicon 样例文件做了上传/检测/推断 UI 冒烟（DOM 截图证据在 extra 流程中），未在 showcase 工作区创建真实新 run（避免污染截图工作区）；真实后端分析数值不在本次前端范围内。
6. 新增面板的英文/暗色只做了 390 宽 DOM 溢出与截图目视检查，未加入 54 张标准矩阵的暗色英文重复拍摄。
