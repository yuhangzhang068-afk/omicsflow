# 第①关：从 FASTQ 一条命令到报告（GSE60450）

日期：2026-12-24。机器：Apple M5（10 核、16 GB 内存），数据与工作目录在外置盘镜像 `/Volumes/OmicsEnv`（随机读写慢，见"耗时"）。

## 命令

```bash
W=/Volumes/OmicsEnv/omicsflow/work/bulkrna
/usr/bin/time -l python -m omicsflow deliver \
  --fastq-dir $W/data/gse60450 --metadata datasets/gse60450/samplesheet.csv \
  --reference-dir $W/refs/mouse_M39 --no-decoy \
  --group-column group --reference luminal_pregnant --contrasts datasets/gse60450/contrasts.yaml \
  --organism mouse --work-dir $W/runs/gse60450_work --out $W/runs/gse60450_delivery
```

输入：GSE60450（PRJNA258286）12 个单端样本，29.6 GB 的 FASTQ；GENCODE vM39 转录本与注释。
首次运行代码提交 `76632c2`；之后只改了 QC 判定（`qc.py`，见"发现的缺陷"），续跑使用该提交之后的代码。

## 实测：每步耗时与峰值内存

| 步骤 | 耗时（秒） | 峰值内存（MB） |
|---|---|---|
| 建索引（不带 decoy，k=31，8 线程，ramLimit 8 GiB） | 206 | 3737 |
| 样本定量（fastp + salmon），12 个样本各一次 | 491–715 | 1095–2078 |
| tximport 基因汇总 | 21（续跑 12） | 870 |
| 整条命令首次运行（含差异、富集、WGCNA、报告） | 8033 | 3918 |
| 整条命令续跑（上游全部跳过） | 770 | 2887 |

逐样本数值在交付包 `0.SupFile/upstream/steps.tsv`；工具版本与参数在同目录 `parameters.json`
（salmon 2.14.0、fastp 1.4.0、tximport 1.40.0；`-l A --gcBias --seqBias`；基因汇总 `lengthScaledTPM`）。

## 索引与 decoy

本次索引**不带 decoy**，大小 2.2 GB。带基因组 decoy 的索引（转录本 + GRCm39 约 3.1 Gb 序列）的构建在本机失败：
运行 2 小时 27 分仍停在第一遍 k-mer 扫描，进程内存只有 1.1 GB，累计读 31 GB、写 41 GB，瓶颈是外置盘镜像的随机读写，
不是内存。已按指令的退路改为不带 decoy，并记录在案。影响：没有 decoy 时，来自未注释基因组区域的读段可能被错配到转录本上，
高估少数基因的计数；本次比对率 90.8–94.1%（decoy 列全为 0）。这一点写入报告局限。

## 比对率

| 样本 | 片段数 | 比对率（%） |
|---|---|---|
| luminal_virgin_1 / 2 | 27488292 / 29250140 | 90.99 / 90.82 |
| luminal_pregnant_1 / 2 | 29432754 / 28856123 | 91.86 / 92.25 |
| luminal_lactate_1 / 2 | 31033466 / 30897754 | 94.03 / 94.10 |
| basal_virgin_1 / 2 | 29694586 / 27935493 | 92.54 / 93.11 |
| basal_pregnant_1 / 2 | 31242550 / 29192073 | 91.07 / 91.19 |
| basal_lactate_1 / 2 | 26866428 / 25056336 | 91.90 / 91.65 |

salmon 对 12 个文库都判为非链特异（`U`）。

## 断点续跑

同一命令第二次运行：14 个上游步骤中 13 个（索引与 12 个样本）显示"已完成，跳过"，基因汇总因标记键不同重新执行（12 秒），
随后重新生成交付包，总耗时 770 秒（首次 8033 秒）。续跑得到与首次相同的 2654 个文件。

## 输入缺失时的报错（真实数据上实测）

- 样本表指向不存在的文件：
  `[deliver] FASTQ 处理失败：输入检查未通过：第 2 行 luminal_virgin_1：找不到 fastq_1 文件 SRR9999999.fastq.gz`
- 参考目录里没有转录本：
  `[deliver] FASTQ 处理失败：参考目录里找不到转录本序列文件（文件名需匹配 transcript(s|ome)?\.(fa|fasta)(\.gz)?$）`

两种情况都在开跑前报错并以非零状态退出，不留下半成品。

## 数据来源与校验（与指令的差异）

指令要求按 ENA 给的 md5 校验。经本机代理从 ENA 下载只有每秒几十到几百 KB，12 个样本在可接受的时间内取不完，
所以读段改从 NCBI 的公开镜像取 SRA 对象：按 NCBI 的 md5 校验 SRA 文件，转成 FASTQ 后逐个核对读段数与 ENA 记录一致
（12 个样本全部一致，记录在各 `*.verified.json`）。ENA 的 FASTQ 文件 md5 因此没有用上。
参考文件三个（转录本、基因组、注释）按 GENCODE 发布的 MD5SUMS 校验，全部通过。

## 发现的缺陷与处理

首次运行的 QC 结论是"不建议交付"，原因有二：

1. 检出基因比例（计数≥10 的基因占矩阵全部基因的比例）按 GENCODE 全部 77270 个基因作分母，
   正常文库检出 14.7–17.7 千个基因就只有 19–23%，被判低于 20%。这是判定规则的缺陷：分母随注释大小变化。
   处理：只有"比例低"且"检出基因数也低于 1 万（失败）或 1.2 万（警告）"才报；较小矩阵上的判定与改前一致。
   单元测试增加一条。改动在 `omicsflow/qc.py`，单独提交。
2. 哺乳期 luminal 两个样本的前 100 个基因占 64% 的读段（超过 50% 的上限），报"文库复杂度低"失败。
   这是组织真实特征（乳汁蛋白基因占读段多数），不是测序质量问题；判定规则保持不变，结论照实保留为"不建议交付"，
   在核对文档与审阅报告里作为局限说明，不为让结论好看而改阈值。

## 报告

`6.Report/report.html`（也复制为 `Report/index.html`）21.9 MB，图嵌入页面，内置浏览器窗格打开上限 20 MB，
因此用系统浏览器打开。报告含"读段与比对"表，交付包内无本机绝对路径（对 `/Volumes/`、`/Users/` 检索结果为空）。

## 已知缺口

- 报告的"可复现"一节仍列出从计数矩阵重跑的命令，没有写出 FASTQ 命令，在第④关补上。
- 带 decoy 的索引未能在本机建成（见上）。
