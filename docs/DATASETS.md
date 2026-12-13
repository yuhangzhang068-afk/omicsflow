# 测试数据登记

用途：`nf-core/rnaseq` 3.28.0 官方 `test` profile 的全部输入。
本项目**只使用这套公开测试数据**，不使用任何真实实验数据。

## 1. 来源与许可证

| 项 | 值 | 核实方式 |
|---|---|---|
| 仓库 | `nf-core/test-datasets` | — |
| 仓库许可证 | MIT（`LICENSE`：`MIT License, Copyright (c) 2018 nf-core`） | 取 `rnaseq` 分支的 `LICENSE` 文件原文 |
| 参考与注释 ref | `626c8fab639062eade4b10747e919341cbf9b41a` | 固定在 `omicsflow/datasets/fetch_testdata.py` |
| fastq ref | `9dd6d014f560e182047992834a8d267214fbccd1` | 同上 |
| 原始数据 | GEO **GSE110004**，标题 "Repression of Divergent Noncoding Transcription by a Sequence-Specific Transcription Factor"，物种 *Saccharomyces cerevisiae* | NCBI eutils `esummary`（`db=gds`）：entrytype `GSE`，**SuperSeries**，49 个样本，公开日期 2018-12-20 |

两个 ref 是**故意固定**的：不固定的话 registry 会随 `rnaseq` 分支的分支头漂移，
而解析分支头要走 GitHub API（匿名调用有配额限制）。

**关于数据本身的许可证：未核实。** GEO 与 ENA 都没有数据许可证字段，
能核实的只有仓库许可证（MIT）与论文许可证（本项目未核实论文的许可证）。
所以"许可清晰"在这里只能说到"仓库 MIT"这一层。

## 2. 文件清单

共 **22 个文件，30,636,939 B（30.6 MB）**。逐文件的 sha256、字节数、实际使用的下载源
记录在 [`omicsflow/datasets/registry.json`](../omicsflow/datasets/registry.json)。

| 类别 | 数量 | 内容 |
|---|---|---|
| 样本表 | 1 | `samplesheet/v3.10/samplesheet_test.csv`（5 个样本、7 个测序运行） |
| 参考与注释 | 7 | `genome.fasta`（234 KB，酵母染色体 I）、`genes.gtf.gz`（含空 transcript_id 的版本）、`genes.gff.gz`、`transcriptome.fasta`、`gfp.fa.gz`、`hisat2.tar.gz`、`bbsplit_fasta_list.txt` |
| 污染筛查参考 | 2 | `GCA_009858895.3_ASM985889v3_genomic.200409.fna`（SARS-CoV-2，30 KB）、`chr22_23800000-23980000.fa`（人 chr22 的 180 kb 片段） |
| 预建索引 | 1 | `salmon_2.11.0.tar.gz`（4.9 MB） |
| fastq | 11 | `testdata/GSE110004/SRR6357070`–`SRR6357076`：4 个双端（7070、7071、7072、7076）+ 3 个单端（7073、7074、7075） |

污染筛查参考是流程自带的 BBSplit 输入（用来在比对前滤掉外源序列），
其中包含一段人源 chr22 序列；它是 nf-core 官方测试数据的一部分，不是本项目引入的数据。

## 3. 演示数据的局限

- 参考序列只有酵母染色体 I（234 KB）。合并计数矩阵实测 **125 行**（126 行含表头），
  首行是 `Gfp_transgene_gene`；README 里写的"124 个注释基因"是注释文件的口径，本次未重新核实。
- 只有 5 个样本，分组为 n=2 / n=2 / n=1。
- 这套数据只够证明"流程能一键跑通"，**不足以展示差异分析与富集**。
  用于展示下游的公开数据集候选见 [docs/research/DOWNSTREAM_SURVEY.md](research/DOWNSTREAM_SURVEY.md) §3。

## 4. 重新生成与校验

```bash
python3 -I omicsflow/datasets/fetch_testdata.py <outdir>
```

- 每个文件先试 `raw.githubusercontent.com`（最多 2 次），失败再回退 `cdn.jsdelivr.net`（最多 3 次）。
- `registry.json` 的 `files` 段（路径、sha256、字节数）可由固定 ref 复现；
  `generated` 时间戳与 `attempts` 列表描述的是产生它的那一次运行，每次都会不同。
- 本次重生（2026-12-13）的实际结果：22 个文件全部下载成功，41 次尝试中 19 次失败
  （全部是 `raw.githubusercontent.com` 读超时），14 个文件由 raw 提供、8 个由 jsDelivr 提供。
- 校验结果：重生的 22 个文件与此前 registry 的 sha256 **逐个一致**（22/22），
  文件集合也完全相同。

## 5. 网络问题

- `raw.githubusercontent.com` 从本机用 Python urllib 与 curl 都间歇性读超时；
  `cdn.jsdelivr.net` 正常。本次 8 个文件靠 jsDelivr 兜底才完成。
- `www.ncbi.nlm.nih.gov` 的 GEO 页面返回人机验证，取不到内容；
  改用 `eutils.ncbi.nlm.nih.gov` 的 `esearch` / `esummary` 接口才拿到 GSE110004 的元数据。
- Docker Hub 不可达；`quay.io` 与 `community.wave.seqera.io` 可达。
