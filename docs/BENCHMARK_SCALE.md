# 规模实测：全基因计数矩阵（O19）

本文件只写**实测到的数字**。没测到的写在最后一节"未验证 / 未核实"，不写推测。

实测时间：2026-12-13 21:12–21:24（+0800）。机器：macOS 27.2.1，arm64，10 核，16 GB 内存；
Python 3.13.9，PyDESeq2 0.7.0，gseapy 1.3.2，pandas 3.1.2，numpy 2.5.5。

## 1. 数据集

| 项 | 值 |
|---|---|
| 仓库 | `nf-core/test-datasets`，分支 `differentialabundance`，提交 `96f0de878b5a5758e0ab5d0a461a6a00c5bf24f3` |
| 文件 | `testdata/rnaseq_featurecounts_merged_gene_counts.tsv`（4,724,309 B，sha256 `6447dfb1df95ab69c2214be7c38059cefdb8ba693f9808df866320624d3bf6b4`） |
| 内容 | 小鼠 featureCounts 计数矩阵，Ensembl GRCm38.81；52,636 个基因 × 24 个样本；全部为非负整数；31,317 个基因至少有一个非零计数 |
| 样本表 | `testdata/rnaseq_featurecounts_sample_preparations.tsv`（3,353 B，sha256 `4fb405c431492dc93223e550c91ca76871c3613b39eff4d2a37f8cbd9c263161`） |
| 仓库许可证 | 分支根 `LICENSE`：MIT License，Copyright (c) 2018 nf-core（1,064 B） |
| **底层实验数据许可** | **未核实**。文件随仓库以 MIT 分发，但原始实验数据的来源与许可没有说明：nf-core/differentialabundance 的 `conf/test_full.config` 只写 "a full-sized test dataset contributed by Oskar Wacker"，该分支的 `testdata/README.md` 未记载出处 |
| 存放位置 | `.cache/o19/`（不入库）；来源、校验值与派生文件登记在 `omicsflow/datasets/scale_registry.json` |

选它的过程（按 TODO 的顺序核实）：

- TODO 第一顺位落空：`differentialabundance` 分支**没有** SRP254919 的全基因矩阵，只有 `modules_testdata/` 里的 top1000cov 子集。
- GEO GSE52778（airway）的 suppl 里只有 FPKM 矩阵与 Cuffdiff diff，**没有原始整数计数**；airway 官方包是 RData，需要 R。
- NCBI 政策页写明站点含投稿人/第三方受版权保护的材料，所以 GEO 投稿数据不能当作已核实的公有领域。
- 同目录的 `bulk_mat.tsv` / `bulk_mat_mouse.tsv` 来自 omnideconv/immunodeconv（GPL），不在允许的许可证内。

**实际使用的子集**：样本表里 `Condition genotype == WT` 的 12 个样本（Sample1–Sample12），

- 分组列 `treatment`：Control 6 个（Sample1–6）、Treated 6 个（Sample7–12）；
- 每组内部 3 个 1H + 3 个 16H，time 与 treatment 正交；
- 对比 `treatment_Control_Treated`（Treated vs Control），设计公式 `~ treatment`；**本节不建模 time 与 batch**（加 `time` 的对比见第 8 节）；
- 派生样本表 `.cache/o19/inputs/samplesheet.csv`（225 B，sha256 `6640d4e9e95ef80a4a9aa2db245bd2d116efac639392e9119880f09d2ffda679`），生成方式见登记文件。

24 个样本超出 TODO 的 6–12 范围，所以只取 12 个；24 样本整体没有测。

## 2. 怎么跑的

`omicsflow demo` 的步骤顺序不变，输入换成这份矩阵与 12 样本样本表。步骤 1（演示数据校验）换成对三个输入文件做 sha256 核对，
其余七步调用的是同一批函数（`cmd_init --yes` → `prepare_inputs` → `run_differential` → `run_enrichment` →
`deliver` → `render_report` → `format_tree` → `build_pack` + crosscheck），脚本在 `scripts/scale_run.py`（入库；数据不入库）。

```bash
/usr/bin/time -l .venv/bin/python scripts/scale_run.py --out .cache/o19/scale
```

GMT 用仓库里已入库的 `omicsflow/datasets/demo/mh.all.v2022.1.Mm.symbols.gmt`（MSigDB mouse Hallmark，CC BY 4.0）。

## 3. 实测数字

两遍（最终代码），`/usr/bin/time -l`：

| 项 | 第 1 遍 | 第 2 遍 |
|---|---|---|
| 墙钟（real） | 16.06 秒 | 16.67 秒 |
| 用户态 / 内核态 | 45.64 / 1.73 秒 | 48.69 / 1.86 秒 |
| 峰值常驻内存（maximum resident set size） | 1,866,055,680 B（≈1.74 GiB） | 1,898,577,920 B（≈1.77 GiB） |
| peak memory footprint | 1.88 GB | 1.80 GB |
| 第 3 步 差异分析 | 12.65 秒 | 13.33 秒 |
| 第 4 步 基因集富集 | 1.60 秒 | 1.61 秒 |
| 第 6 步 中文报告 | 0.05 秒 | 0.06 秒 |
| 第 8 步 数值核对（含生成核对包） | 0.96 秒 | 0.98 秒 |

同一台机器上的离群值：机器负载高时有 1 遍 39.37 秒（差异分析 fit 21.9 秒）；修复前那 1 遍 70.65 秒（见第 5 节）。

流程产物：

| 项 | 值 |
|---|---|
| 差异结果表 | 52,636 行 × 8 列（标准列） |
| 进入多重检验的基因（padj 非空） | 10,219（独立过滤的 baseMean 阈值约 170.75；23,449 个基因全零） |
| 显著基因（padj < 0.1） | 45（上调 18、下调 27）；padj < 0.05 共 25 个，< 0.01 共 13 个；最小 padj 3.58e-05 |
| 富集 | 排序基因 29,168 个；GMT 里 50 个基因集**全部**进入检验；FDR < 0.25 的 27 个 |
| 报告 HTML | 531,335 B（518.9 KB）；其中 5 张 base64 图 491 KB，文本 22 KB；7 张表共 65 个 `<tr>` |
| 报告打开速度 | 无头 Chrome 整页渲染 0.48–0.70 秒（3 次）；同法测 347 KB 的演示报告 0.48–0.52 秒 |
| 交付包 | 32 个文件、29 MB（`4.Differential/` 23 MB，`0.SupFile/` 里的核对包 4.7 MB） |
| crosscheck | verify 24/24 VERIFIED、0 REFUTED、0 UNVERIFIABLE、0 INVALID（退出码 0，0.53 秒）；启发式基线 0 条发现 |

## 4. 合理性检查

- **padj 分布**：被检验基因里 96.42% 的 padj ≥ 0.999，45 个 < 0.1；中位数 0.99993。信号稀疏但不异常。
- **p 值分布偏保守**：p < 0.05 占 2.55%（零假设下 5%），p < 0.01 占 0.82%（1%）→ 没有膨胀。
- **MA 图**：45 个显著点都落在中高表达区，|log2FC| 很小（|log2FC| ≥ 1 且 padj < 0.1 的只有 1 个）；低计数区的横向条纹是整数计数的正常表现。
- **PCA**：PC1（57.6%）主要由 time（1H/16H）驱动，treatment 在 PC2 上分离；因为 time 与 treatment 正交，未把 time 放进模型。
- **富集**：最高的几条是 HALLMARK_MYC_TARGETS_V2（NES 2.37，FDR 0）、MTORC1_SIGNALING（−2.22）、HYPOXIA（−2.11）、CHOLESTEROL_HOMEOSTASIS（−2.06）、GLYCOLYSIS（−1.89）。
  gseapy 警告 `Duplicated values found in preranked stats: 18.39% of genes`：低计数基因的 stat 相同所致，属数据性质，未改。
- **报告表格**：只嵌 Top 20 基因表并链到完整 tsv，全页 65 个 `<tr>` → 不存在"2 万行表格卡顿"，无需改成 Top N。
- **crosscheck**：全基因包与演示包结论一致（24/24 VERIFIED）。

## 5. 发现并修的问题（修完重测）

1. **核对包生成是 O(n²)**（`omicsflow/claims_pack.py`）：统计 `gene_id` 出现次数时对每一行再扫一遍全表。
   52,636 行时第 8 步耗时 **55.26 秒**（占当时全流程 69.77 秒的 79%）。改成 `collections.Counter` 一次计数后，
   第 8 步 0.96–0.98 秒，全流程约 16 秒；行为不变（重复 `gene_id` 仍不出 `csv_cell` 主张），
   新增单测 `test_duplicate_gene_id_gets_no_csv_cell_claim`。
2. **火山图图例与着色规则不符**（`omicsflow/plots.py`）：着色要求 `padj < alpha` **且** `|log2FC| ≥ 1`，
   图例却写"不显著 / 上调 / 下调"。全基因表上 45 个显著基因有 44 个被画成灰色"不显著"。
   图例改为"不显著或 |log2FC| < 1 / 显著下调 / 显著上调"（阈值取实际参数）。
3. **PCA 样本标签被坐标轴裁掉**（12 样本时最外侧的几个）→ 加 `ax.margins(x=0.12, y=0.06)`。

第 2、3 条改了演示报告里的图，所以重新生成了 `deliverables/demo`（报告 361,069 B = 352.6 KB）并按原切点重拍
`docs/images/report_1..4.png`（张数与尺寸不变，四张逐张看过）。

## 6. 未验证 / 未核实

- 24 样本整体、genotype（WT vs KO）对比、batch 作为 blocking factor 的规模表现：**没有跑**。
- 底层实验数据的来源与许可：**未核实**（见第 1 节）。
- 报告"打开速度"只在无头 Chrome 里测过，没有在真实浏览器窗口里量。
- 只在这一份数据集、一个对比上测过；`--engine da`（nf-core/differentialabundance）受门 G2 约束仍未跑。
- 没有测其他 GMT、其他物种或更小/更大的矩阵。

## 7. 复现

```bash
# 1. 取数据（放 .cache/，不入库）
mkdir -p .cache/o19/data
curl -L -o .cache/o19/data/rnaseq_featurecounts_merged_gene_counts.tsv \
  https://raw.githubusercontent.com/nf-core/test-datasets/96f0de878b5a5758e0ab5d0a461a6a00c5bf24f3/testdata/rnaseq_featurecounts_merged_gene_counts.tsv
curl -L -o .cache/o19/sample_preparations.tsv \
  https://raw.githubusercontent.com/nf-core/test-datasets/96f0de878b5a5758e0ab5d0a461a6a00c5bf24f3/testdata/rnaseq_featurecounts_sample_preparations.tsv
shasum -a 256 .cache/o19/data/rnaseq_featurecounts_merged_gene_counts.tsv   # 6447dfb1…

# 2. 派生 12 样本样本表（sample,treatment；WT 样本，Secondary Name → sample，Condition treatment → treatment）

# 3. 跑同一流程并记耗时与内存
/usr/bin/time -l .venv/bin/python scripts/scale_run.py --out .cache/o19/scale
```

`scripts/scale_run.py` 在仓库里；它的内容就是 `omicsflow/demo.py::cmd_demo` 第 2–8 步的调用顺序，把三个输入路径换成上面的文件。数据本身放 `.cache/o19/`，不入库。

## 8. O23 多因素设计：加 time 协变量（2026-12-14）

同一份矩阵、同样的 12 个 WT 样本，只把 `time`（1H / 16H）作为协变量写进 `design.yaml` 的 `covariates`：

```bash
.venv/bin/python scripts/scale_run.py --out .cache/o19/scale_time \
    --samplesheet .cache/o19/inputs/samplesheet_time.csv --covariates time \
    --timings .cache/o19/scale_time_timings.json
```

样本表 `.cache/o19/inputs/samplesheet_time.csv`（272 B，sha256
`b5b57df0ec429f1b45aaa399f0d9779865db2aa047307adad41ead121a79949c`）由 `.cache/o19/sample_preparations.tsv`
的 12 个 WT 行派生，列为 `sample,treatment,time`（Control 与 Treated 各 3 个 1H + 3 个 16H，time 与 treatment 正交）。

两次运行在同一会话里先后跑（2026-12-14），机器与第 1 节相同：

| 项 | 不加 time | 加 time |
|---|---|---|
| 设计公式（`engine.json` 记录） | `~ treatment` | `~ time + treatment` |
| 显著基因（padj < 0.1） | **45** | **949** |
| 上调 / 下调 | 18 / 27 | 445 / 504 |
| 有 padj 的基因 | 10,219 | 11,845 |
| 富集：检验的基因集 / FDR < 0.25 | 50 / 27 | 50 / 43 |
| 排序基因 | 29,168 | 29,168 |
| 报告 | 527.2 KB | 522.9 KB |
| 总耗时 | 15.32 秒 | 15.69 秒 |
| 峰值 RSS | 1,873,461,248 B | 1,923,858,432 B |
| 第 8 步数值核对 | 24/24 VERIFIED | 24/24 VERIFIED |

**如实记录**：加 `time` 后显著基因从 45 变成 949（约 21 倍），有 padj 的基因从 10,219 变成 11,845。
两次运行是同一流程、同一份数据，唯一差别是设计公式。样本表里 time 与 treatment 正交，
所以这不是"修好了混杂"，而是把一个与处理正交、但方差很大的因素从残差里拿出来之后检验效能的变化；
本文件只记数字，不做生物学解释。

未验证：只测了这一个协变量、这一个对比；`batch`（b1/b2/b3）作为协变量没有测；
两个以上协变量的设计没有测；协变量与分组**完全混杂**时的报错只用单测覆盖，没有在真实数据上触发过。
