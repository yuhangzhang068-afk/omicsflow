# OmicsFlow 客户交付作战手册（CLIENT PLAYBOOK）

面向：接单/售前/交付工程师。原则：先确认边界，再报价；只承诺已验证范围；所有数字有文件证据；客户数据只在本机处理。
配套文件：`docs/CLIENT_ONE_PAGER.md`（产品一页纸）、`docs/DISCLAIMER.md`（免责声明与验证边界）、`docs/CLIENT_SCENARIOS.md`（三场景实跑记录）、`docs/CLIENT_DRILL.md`（旧版代谢组合同演练）。

## 1. 询价问卷（首次沟通 10 问）

把答案直接写进 `omicsflow templates` 生成的 `01_intake_checklist.md` 与 `02_scope_statement.md`。

1. **研究问题**：想回答哪 1–3 个具体问题？是差异、分群、细胞类型、空间域，还是只做 QC/交付？
2. **组学类型**：16S / bulk RNA-seq / 单细胞 / 空间转录组 / 代谢组 / 多组学？是否已有其他组数据需要对照？
3. **样本设计**：样本数（生物学重复数）、分组/对照与目标组、是否有批次/时间点/协变量？每样本几个技术重复？
4. **交付输入格式**：计数矩阵/定量表（含首列 ID 与样本列）还是 10x mtx/h5ad/Visium outs？没有 FASTQ 也能做下游；有 FASTQ 需另谈上游。
5. **参考与注释**：物种（human/mouse）、参考基因组/注释版本、16S 区域/分类器；RNA-seq 是否有本地 GMT（KEGG 需客户自备许可）。
6. **特殊分析**：多因素设计、配对样本、伪批量差异、细胞通讯/轨迹/去卷积等探索性模块是否必须？接受标「探索性」吗？
7. **交付物**：只要结果包与报告，还是要中英双语、图版册、一页纸、可编辑表？是否要求重新分析/变更轮次？
8. **时间要求**：期望交付日期；数据到达时点；是否需中途里程碑。
9. **数据合规**：能否提供已去标识化数据？来源与使用许可；是否含个人隐私/临床敏感信息；是否接受本地离线处理与结项后销毁。
10. **预算与决策人**：预算区间/决策流程；示例费率是否需按合同调整；谁验收（PI/学生/项目经理）。

**停止条件（D0）**：客户要求外传真实数据到云端模型、要求诊断/临床结论、要求保证生物学结论、要求 KEGG 内置或未授权数据、要求用 Docker/系统级安装而我们不允许——先暂停并转人工确认，不自行承诺。

## 2. 数据收集模板

### 2.1 样本表（必需，UTF-8 TSV/CSV，一发现重复 ID 即停止）

```tsv
sample	group	batch	timepoint
S01	Control	B1	0h
S02	Control	B1	0h
S03	Treated	B2	24h
```

- `sample` 必须与矩阵列名一一对应；`group` 是分组列；`batch`/`timepoint` 是协变量，可留空但要有列名；不得有合并单元格、中文空格、重复样本名。
- 对照/目标组要在 `design.yaml` 或对话中显式指定（例：Control → Treated）；不要依赖字母顺序猜。
- 单细胞：另给 `sample`、`group`、`batch` 的细胞级注释表（TSV/CSV），或 `.h5ad` 的 `obs` 列。

### 2.2 定量输入

| 模态 | 必需输入 | 可选/不允许 |
|---|---|---|
| bulk RNA-seq | `counts.tsv`（首列 gene id + 每样本一列整数计数）；`samplesheet.csv` | 基因名/注释列；不直接接收 FASTQ（上游另议） |
| 16S 扩增子 | `table.tsv`（首列 feature_id + 每样本列 + taxonomy 列可选）；`observations.tsv` | 原始 FASTQ 不做 DADA2/ampliseq 上游 |
| 单细胞 | 10x `matrix.mtx(.gz)` / `features.tsv` / `barcodes.tsv` 目录，或 `.h5` / `.h5ad` | 不做 CellRanger/STARsolo 上游；细胞级 `.h5ad` 优先 |
| 空间转录组 | Visium `outs/`（含 filtered_feature_bc_matrix.h5、tissue_positions）或带 `obsm['spatial']` 的 `.h5ad` | 去卷积需另给单细胞参考；Visium HD / Slide-seq 当前不支持 |
| 代谢组 | 定量表（首列 metabolite id 或一列注释 + 样本列）；`observations.tsv`；比值/通路表可选 | 不内置代谢通路库，客户须提供通路表 |

### 2.3 接收与版本

1. 客户文件放 `received/`，记录文件名、字节数、sha256（见 `docs/client_scenarios_result.json` 样例）。
2. 只读原件，不修改；在工作副本上运行，交付包保留输入副本用于复现。
3. 任何列名/分组/阈值变化须写 `04_change_log.md` 并重跑；已发布版本不原地覆盖。
4. 结项按合同执行 `05_data_destruction_record.md`，区分「接收工作副本已删除」与「交付包按合同保留」。

## 3. 范围与报价

先跑透明报价（默认价为示例费率，可按合同 `--rates-json` 覆盖）：

```bash
PYTHONPATH=. .venv-sc/bin/python -m omicsflow quote --samples 12 --analyses rnaseq --out quote.json
PYTHONPATH=. .venv-sc/bin/python -m omicsflow quote --samples 222 --analyses amplicon --out quote.json
PYTHONPATH=. .venv-sc/bin/python -m omicsflow quote --samples 1 --analyses scrna --out quote.json
```

| 分析 | 基础费 (CNY) | 每样本 (CNY) | 工时模型（人时） | 样本数口径 |
|---|---:|---:|---:|---|
| rnaseq | 1500 | 60 | 4.0 + 0.25×n | 样本表行数 |
| enrichment | 800 | 0 | 2.0 | 固定 |
| amplicon | 1200 | 90 | 4.0 + 0.15×n | 样本表行数 |
| metabolomics | 1500 | 80 | 4.0 + 0.25×n | 样本表行数 |
| scrna | 4500 | 350 | 10.0 + 0.75×n | 生物学样本数（非细胞数）；含 ≤5 万细胞 |
| spatial | 4500 | 0 | 10.0 + 2.0×n | 切片数；仅 Visium spot 级 |

- 复杂度系数：basic 0.8 / standard 1.0 / complex 1.5；额外专家工时 500 CNY/h（可调）。
- 报价不含测序、湿实验、耗材、税费、差旅、未列出的分析类型；含 1 次因客户输入更正引起的范围内重跑，新增分析按新工单。
- 不在默认范围：FASTQ 上游、Docker 流程、KEGG 内置、CellChat/CellPhoneDB 等完整通讯推断、去卷积（无参考时）、Visium HD/Slide-seq、临床诊断。
- 三场景实际报价（本次演练，示例费率）：16S 222 样本 21,180 CNY（37.3 h）；RNA-seq 12 样本 2,220 CNY（7.0 h）；单细胞 1 样本 4,850 CNY（10.75 h）。

## 4. 从客户文件到交付包（命令级流程）

> 所有命令均在仓库根目录执行；`PYTHONPATH=. .venv-sc/bin/python -m omicsflow ...` 等价于安装后的 `omicsflow ...`。

### 4.1 16S（客户自定义文件）

1. 建客户注册表（复制 `datasets/gate_registry.json` 的条目，改 `id` 与 `input.table`/`input.observations`），把路径指向 `received/`，不要指向公共导出缓存。
2. 运行：`omicsflow gate --registry <客户注册表> --dataset client_16s --out <out> --report-dir <out>`。
3. 产出：编号交付包（`00.ReadMe.html`、`1.QC`…`6.Report`、`0.SupFile/crosscheck_pack`、`result_tree.html`、`delivery.json`），实测 79 文件、34/34 VERIFIED、0 REFUTED。
4. 单独快速看结果可用 `omicsflow amplicon --table ... --observations ... --out ...`（15 s 级，但输出不是完整编号交付包，不能当作最终交付）。

### 4.2 bulk RNA-seq

```bash
omicsflow project init --dir work/client_rnaseq --name client_rnaseq \
  --counts received/counts.tsv --samplesheet received/samplesheet.csv --yes
# 打开 work/client_rnaseq/project.yaml 核对 group_column / contrasts / alpha / gene_set
omicsflow project validate --dir work/client_rnaseq
omicsflow project run --dir work/client_rnaseq
```

- 产出 `work/client_rnaseq/results/`（实测 71 文件、24/24 VERIFIED、0 REFUTED）：QC、PyDESeq2 差异、GSEA、单文件 HTML 报告、`0.SupFile/crosscheck_pack`、`run_manifest.json`。
- 实测 12 样本耗时 56.2 s（init 0.7 s + run 55.5 s），含 1 条 QC warn（所有样本均 0 的基因 21,319 个；需在交付说明中写明，不隐藏）。

### 4.3 单细胞

```bash
omicsflow scrna --input received/10x --out results/client_pbmc3k \
  --name client_pbmc3k --organism human [--observations meta.tsv \
  --group-column group --sample-column sample --batch-column batch \
  --reference ctrl --target stim]
```

- 产出诺禾式编号交付包（实测 100 文件、21 图、99/99 VERIFIED、0 REFUTED；PBMC3k 2564 细胞 × 13672 基因、9 簇），含 `00.ReadMe.html`、`99.Report/report.html`、`98.SupFile`、`MD5.txt`。
- 独立 CLI 默认不跑 R 参考对照（`engine_reference.json` 标 `not_run_in_cli`）；如果合同要求参考对照，需另跑 `scripts/scrna/reference_compare.py` 并作为补充文件交付。

### 4.4 交付前检查清单

- [ ] 报告语言与书名、项目名、客户名正确；报告含「数据与分析流程」与免责声明节。
- [ ] 数值核对徽章：记录 total / verified / refuted / partial；绝不把 PARTIAL 写成全部通过。
- [ ] `delivery.json`、`MD5.txt`（新模态）与文件一致；文件数、图数、样本数可复核。
- [ ] 已如实列出偏差/未验证项/探索性模块（见 `docs/DISCLAIMER.md`）。
- [ ] 一页纸已生成（参考 `.cache/client_scenarios/<场景>/onepager.md` 模板）并附报价。
- [ ] 数据销毁/保留按合同执行并留记录。

## 5. 交付话术

### 5.1 口头/会议（60 秒版）

「这次我们按合同范围只做下游已验证分析，输入是您给的计数矩阵/表，不做上游测序流程。交付包里有编号目录、每级 README、单文件网页报告、结果表、图件、运行参数和软件版本；所有报告数字都用 agent-crosscheck 与数据表逐条核对过，本次是 N/N VERIFIED、0 REFUTED。报告里也写明这次未验证或探索性的部分，比如……。您可以先打开 `00.ReadMe.html` 或 `report.html`，10 分钟内看完主结果；附件的一页纸有范围、报价和下一步。」

### 5.2 邮件模板

```
主题：OmicsFlow 交付包说明 — <项目名>

<客户称呼>，您好：

附件是本次 <分析类型> 的交付包（<文件数> 个文件，<大小>）与一页纸。
- 打开顺序：00.ReadMe.html → 报告 report.html → figures/ 图件 → 0.SupFile/crosscheck_pack/verify_report.json
- 数值核对：<verified>/<total> VERIFIED，0 REFUTED（如有 PARTIAL/偏差请在此列出）
- 质量提示：<QC warnings / 限制 / 探索性说明>
- 报价与范围：见一页纸；变更或新增分析按新工单处理。

数据仅在本机处理；工作副本已按约定 <保留/销毁>（见销毁记录）。
如需 15 分钟线上走读，可约 <时间>。祝好。

<交付人>
```

### 5.3 交付时必须主动说出的限制

- 数值核对只验证「报告数字 = 数据表数字」，不证明统计模型或生物学结论正确；报告不自动生成生物学结论。
- 已知偏差：`sc_pbmc3k` 的 marker Jaccard / 逐细胞注释一致度未达预登记阈值；`rnaseq_o19` 的 edgeR 显著集合不一致；空间只验证了 1 张切片且去卷积未运行。按对应项目实际情况复述，不隐藏、不改阈值。
- 16S 独立 `amplicon` CLI 无编号交付目录与图库；交付走 `gate` 客户注册表路径。代谢组尚未接入 Web 执行器。
- 旧 3 模态（RNA-seq/16S/代谢组）仍部分使用旧目录骨架，未全部迁移到诺禾编号目录（`docs/DELIVERY_LAYOUT.md`）。

## 6. 常见追问回答（FAQ）

**Q1：你们的数字和我用 DESeq2/Seurat 跑的不一样？**
A：先看阈值与版本（默认 PyDESeq2 alpha=0.1、BH 校正；单细胞注释面板/SingleR 版本），再看是否为伪批量而非单细胞 Wilcoxon；报告记录了参数与版本，但不会替您判断哪种更适合论文，可加一次对照分析（另计工时）。

**Q2：能保证某个基因显著/某细胞类型比例有差异吗？**
A：不能承诺结论；我们交付的是可核对的计算输出与限制。显著性取决于设计、样本量与阈值；样本不足时只输出描述性结果。

**Q3：你们做了多重检验校正吗？**
A：RNA-seq 默认 DESeq2 Wald + BH；16S 差异方法是各方法自身校正后取共识；单细胞伪批量使用 DESeq2 并对细胞类型内比较校正。阈值与规则见对应 `docs/*_RULES.md` 与报告方法学节。

**Q4：为什么有 PARTIAL/“待核”，不是 100% VERIFIED？**
A：每项主张按方向、分组、单位、统计量、因果措辞等维度逐条核对；源文件没记录的维度会如实标 PARTIAL，不会为了好看写通过。本次交付会列出明细。

**Q5：KEGG/GO 富集能做吗？**
A：MSigDB Hallmark 与 GO（C5 CC/MF/BP，mouse/human）可离线跑；KEGG 因许可限制不内置、不自动下载，客户须提供有授权的本地 GMT 才能接入。

**Q6：能处理 FASTQ 或帮我们比对定量吗？**
A：本轮已验证范围从计数矩阵/定量表/10x 矩阵开始，不含 FASTQ 上游与 Docker 流程；如需要，可另立范围并在验证后报价。

**Q7：多样本/批次/配对设计支持吗？**
A：支持分组+批次/协变量建模；单细胞多样本可 Harmony 整合与伪批量 DESeq2（需提供 sample/group/batch 列）；具体对比在 `project.yaml` / CLI 参数中显式写出，不靠猜。

**Q8：Visium HD / Slide-seq / 去卷积 / 细胞通讯呢？**
A：当前只验证 10x Visium spot 级；去卷积需另给单细胞参考（无参考明确不做）；配体-受体为探索性且在 gate 确定性模式下固定 `not_run`，不当作结论交付。

**Q9：数据会上传到云端或 AI 吗？**
A：默认完全本地运行，Web 只绑定 127.0.0.1；数据不离开本机、不上传。结项按合同销毁工作副本并留记录。

**Q10：多久能交付？**
A：公开数据实测墙钟：16S 222 样本 58 s（gate 含复现/参考）、RNA-seq 12 样本 56 s、单细胞 2564 细胞 51 s；真实项目排期按样本量、变更轮次与上游数据质量另估，不把 demo 时间当承诺。

**Q11：交付后能改阈值/重跑吗？**
A：包含 1 次因客户输入更正引起的范围内重跑；阈值/分析范围变更写入变更记录并按新工单评估，不覆盖已交付版本。

**Q12：可以用于临床诊断/发文章前结论吗？**
A：不可以。当前是研究与分析交付工具，不提供临床诊断或医疗建议，也不替代统计学/生物学专家审阅；详见 `docs/DISCLAIMER.md`。

## 7. 演示脚本（5 分钟 / 15 分钟）

### 5 分钟（售前快览）

1. `bash scripts/demo_for_client.sh --prebuilt`：打开 `demo_ready/index.html`（1 min）。
2. 展示 PBMC3k 报告：`00.ReadMe.html` → 核对徽章 → 一张图 → 局限节（2 min）。
3. `omicsflow quote --samples 4 --analyses scrna,spatial,rnaseq` 展示透明报价与工时（1 min）。
4. 说明本地离线、数据边界与下一步问询问卷（1 min）。

### 15 分钟（技术走读）

1. 5 分钟：同上，走一遍「客户文件→检测→参数→运行→结果」Web 页面（PBMC3k 子集或预生成截图）。
2. 5 分钟：命令行现场跑 `omicsflow scrna --input .cache/scrna/pbmc3k/filtered_gene_bc_matrices/hg19 --out /tmp/of_demo --organism human`，展示 `verify_report.json` 与 `MD5.txt`。
3. 3 分钟：讲三客户场景实跑结果与卡点（`docs/CLIENT_SCENARIOS.md`），含报价单。
4. 2 分钟：读 `docs/DISCLAIMER.md` 的已验证/未验证边界与数据合规，回答 FAQ。

## 8. 本次三场景演练实测（2026-12-18）

| 场景 | 输入 | 交付包 | 报告 | 数值核对 | 墙钟 | 示例报价 | 结果 |
|---|---|---:|---|---|---:|---:|---|
| 16S（222 样本） | `received/table.tsv` + `observations.tsv` | 79 文件 | `6.Report/report.html` | 34/34 VERIFIED，0 REFUTED | 58.1 s | 21,180 CNY / 37.3 h | 通过 |
| bulk RNA-seq（12 样本） | `received/counts.tsv` + `samplesheet.csv` | 71 文件 | `6.Report/report.html` | 24/24 VERIFIED，0 REFUTED | 56.2 s | 2,220 CNY / 7.0 h | 通过（1 条 QC warn） |
| 单细胞（PBMC3k，1 donor） | `received/10x/` | 100 文件 | `report.html`（+`99.Report/`） | 99/99 VERIFIED，0 REFUTED | 51.2 s | 4,850 CNY / 10.75 h | 通过 |

证据：`docs/client_scenarios_result.json`、`docs/CLIENT_SCENARIOS.md`；每场景目录 `.cache/client_scenarios/<场景>/onepager.md` 与 `quote.json`（本地缓存）。重跑脚本 `scripts/gate/client_scenarios.py`。

卡点与限制：
- 16S 独立 CLI 输出不是诺禾编号交付包；本次用 `gate` 客户注册表入口（新增支持 `input.table`/`input.observations` 直接接收客户文件），该入口在 `omicsflow/gate.py`。
- 单细胞演练未跑 R 参考对照；`engine_reference.json` 在 CLI 路径标 `not_run_in_cli`。
- RNA-seq 有 1 条 QC 警告（全零基因 21,319 个），已如实保留并在报告中展示。
