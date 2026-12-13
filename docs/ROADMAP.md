# 路线图

本项目当前**只做 bulk RNA-seq 一条线**（nf-core/rnaseq 3.28.0）。下面按"已经做完并实测 / 还没做 / 本机不做"分开写；
除特别标注外，未做的部分均为**设计意图，尚未实现，也未实测**。

## 0. 现状（2026-12-13）：M1 已交付并实测

| 能力 | 状态 | 怎么验证 |
|---|---|---|
| 输入层：`design.yaml` 中文问答 + 样本表 → `observations.tsv` / `contrasts.yaml`（按样本 ID 去重） | **已实现、已单测** | `omicsflow init --yes`、`omicsflow prepare` |
| 差异分析：PyDESeq2 0.7.0，标准列 + `normalised_counts.tsv` / `vst_counts.tsv` / `engine.json` | **已实现、已实测** | 演示数据 1,000 基因 × 6 样本，显著 5 个，2.3 秒 |
| 图表：PCA、样本距离、火山图、MA 图（matplotlib，Okabe-Ito 配色，中文字体已验证） | **已实现、已实测** | 4 张图逐张看过，无方块字 |
| 富集：gseapy 1.3.2 本地 GMT prerank，全程离线 | **已实现、已实测** | 屏蔽 socket 后结果一致 |
| 交付目录：`0.SupFile … 6.Report` + 每级 `readme.txt` + `result_tree.html` + `delivery.json` | **已实现、已实测** | 演示输出 14 个文件；Day-1 真实输出 1,047 个文件只读核对 0 未归类 |
| 中文报告：Jinja2 单文件、图片 base64、零外链、不写结论 | **已实现、已实测** | 无头 Chrome 整页截图逐屏看过 |
| 一条命令：`omicsflow demo --out deliverables/demo` | **已实现、已实测** | 干净克隆里只用 README 三条命令跑通；51 个单测全过 |

门禁：提交前 `scripts/precommit_check.py`（无 `/Users/`、无邮箱、无令牌、无 >2 MB 文件）+ 全量单测。

## 1. 当前范围（MVP-1）

- 上游：nf-core/rnaseq（比对、定量、质控）。
- 下游：**默认 PyDESeq2 + gseapy（主机 Python，无需 Docker）**；nf-core/differentialabundance 作为可选引擎，
  受门 G2 约束（见 `../GATES.md`）。两个引擎输出同一套标准列，交付层与报告层不关心引擎
  （见 `docs/ARCHITECTURE_DRAFT.md` §7）。
- 一键命令、交付目录、每级 readme、中文报告层、可复现记录——已实现（见第 0 节）。
- **上游只在演示用的小参考序列上实测**（酵母染色体 I，124 个基因）。大基因组的自动下载与索引构建**只做接口设计**：
  本机 16 GB 内存跑不了 STAR 建人类或小鼠索引（官方文档给出的内存需求远高于本机上限；具体数值本次未核实），
  这类索引构建放到有足够内存的机器或云端执行。

## 2. 计划中的后续线（未实现）

| 方向 | 计划 | 现状 |
|---|---|---|
| 16S / 扩增子（nf-core/ampliseq） | 复用同一套交付目录与 manifest 规范 | **不做**。镜像大、占磁盘，本机一次都没真跑过；第 1 天遗留的 16S 镜像与桩目录已清理 |
| 靶向代谢组 | 同上，交付目录与 manifest 复用 | 未实现 |
| 多组学整合 | 读取各组学线产出的标准化结果接口做联合分析 | 未实现。标准化接口已在 M1 固定（计数矩阵 / 样本信息表 / 差异结果表的列名与格式），为整合模块留了入口 |
| 单细胞 | 计划中 | 未实现，见第 3 节 |

## 3. 为什么单细胞原始数据与全基因组变异检测不在本机跑

- **算力**：开发机是 arm64 笔记本，16 GB 内存；colima 虚拟机只有 8 核 / 8 GiB。
  单细胞与变异检测流程的常规内存需求远超这个量级，容器里的 Java/R 工具会按 `task.memory` 申请堆而直接起不来
  （第 1 天的 BBSplit 就是因为要 12 GB 堆而在 8 GiB 虚拟机里失败的）。
- **磁盘**：本机是 460 GB 内置盘，没有外置盘，也没有归档出口；项目曾把宿主机空闲压到 11 GiB。
  外置硬盘到货之前，不做会让宿主机空闲低于 30 GiB 的事；低于 20 GiB 立即停工。
- **结论**：这两类分析只保留接口与文档，不在本机实测；要跑请用有足够内存与存储的机器或云端。

## 4. 特色功能

- `omicsflow init`：中文选择题问答，生成 `design.yaml`（实验设计声明）——**已实现**。
- `omicsflow/plugins/`：只留扩展点，不实现具体插件。

## 5. 借鉴优先

每个模块动手前先做 30–60 分钟的借鉴调研，写进 `docs/research/`，写清"借什么、补什么、自己做什么"，
作者认可后再动手。M0.5 的调研结论见 `docs/research/DOWNSTREAM_SURVEY.md`；
M1 的逐项实查（版本、许可证、体积、能否装）见 `docs/research/BORROW_LIST_M1.md`，
登记在 `docs/THIRD_PARTY.md`。

## 6. 下一批要做的事（按优先级，均未做）

1. **对真实 rnaseq 输出跑一遍 `omicsflow deliver`**：现在只对 Day-1 目录做过只读核对，对合成夹具走过复制路径。
2. **nf-core/differentialabundance 引擎（门 G2）**：需要 Docker 与 amd64 镜像；`--engine da` 现在直接拒绝。
3. **溯源端到端验证**：`workflows/config/provenance.config` 已提供，但需要重跑一次完整 rnaseq（28 GB 镜像，等外置盘）。
4. **持续集成**：现在没有 CI；门禁只在提交前手动跑。
5. **上游在真实数据上实测**：需要外置盘与更大内存的机器。
6. **报告的浏览器交互验收**：表格排序脚本没在浏览器里点过，打印样式没出 PDF 核对。
