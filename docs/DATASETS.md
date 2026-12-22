# 公开输入核验与演练登记

## P1 公开输入

[机器清单](../datasets/public_inputs.json) 记录 5 组、29 个文件的来源、预期字节数和 SHA-256，共 449,532,606 字节。在线核验下载完整文件并核对本地副本，未命中时才新增缓存，已有内容不符则报错。耗时指文件核验，不包括分析。原始数据许可与代码许可分开核对。演练须另有订单、真实交付树、参考对照与陌生执行者记录，目前这五组均未计入 O10。

| 输入 | 形态 | 用途及限制 |
|---|---|---|
| rnaseq_o19 | 计数矩阵和样本表 | 下游候选，底层实验的许可尚未核实 |
| rnaseq_gse110004 | nf-core 测试 FASTQ、参考、注释和配置 | 上游集成测试，须另核裁剪范围、物种和可用分析族 |
| sc_pbmc3k | 已过滤的 10x 矩阵 | 下游质控对照，无法证明比对流程 |
| sc_pbmc_multi | GEO GSE96583 矩阵归档和第二批标注 | 多样本下游候选，细胞类型真值仅供评估 |
| sp_mouse_brain | 已处理的 H5AD | 空间下游对照，原始 Space Ranger 目录与图像另验 |

2026-12-20 [在线和离线回执](evidence/public-inputs.json) 覆盖 29/29 个文件。校验耗时含网络下载和已有文件的本地读取。

| 输入 | 文件数 | 字节 | 在线核验秒数 |
|---|---:|---:|---:|
| rnaseq_o19 | 2 | 4,727,662 | 5.63 |
| rnaseq_gse110004 | 22 | 30,636,939 | 77.08 |
| sc_pbmc3k | 1 | 7,621,991 | 5.22 |
| sc_pbmc_multi | 3 | 77,229,236 | 21.12 |
| sp_mouse_brain | 1 | 329,316,778 | 55.86 |

从仓库根目录运行。镜像须挂载，缓存只在外置卷。

```sh
bash scripts/env_task.sh public-inputs 2 1 0.5 0.5 python3 -B scripts/public_inputs.py --online
python3 -B scripts/omics_volume.py python3 -B scripts/public_inputs.py
```

在线与离线记录分别在 `.cache/public-online.json`、`.cache/public-local.json`。下文是旧版单项测试记录。

### 历史测试输入

`nf-core/rnaseq` 3.28.0 官方 `test` profile 的全部输入。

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

## 6. 差异分析演示数据（nf-core/differentialabundance 2.0.0 的 `test` profile）

用途：差异分析与富集的演示。上面那套酵母数据只有 124 个基因、n=2/2/1，不适合做差异演示，
所以下游演示改用这套小鼠数据（**3 对 3**）。

### 6.1 来源与许可证

| 项 | 值 | 核实方式 |
|---|---|---|
| 仓库 | `nf-core/test-datasets` | — |
| 仓库许可证 | MIT | 同 §1 |
| 引用它的流程 | `nf-core/differentialabundance` 2.0.0，`conf/testdata/rnaseq.config` | 取 jsDelivr 上的原文 |
| `modules` 分支 ref | `5c30c7272b4e3483236e6d5ab3afeb2d457ed0b0`（2026-12-10） | `api.github.com/repos/nf-core/test-datasets/commits/modules` |
| `differentialabundance` 分支 ref | `96f0de878b5a5758e0ab5d0a461a6a00c5bf24f3`（2026-05-14） | 同上，`commits/differentialabundance` |
| 原始数据 | SRA **SRP254919** / GEO **GSE147920**，研究标题 "Mitochondrial transfer of the mutant human ND6T14484C gene causes visual loss and optic neuropathy"，物种 *Mus musculus* | 样本表 `study_title` 列（上游文件自带） |
| 基因集 | MSigDB 小鼠 Hallmark `mh.all.v2022.1.Mm.symbols` | 文件名；许可证见下 |

**数据本身的许可证：未核实，仅用于演示。** 能核实的只有仓库许可证（MIT）。
M0.5 调研记下"源论文为 CC BY-NC-ND"，本轮**没有重新核实**，所以不把它当结论写。

**基因集许可证：已核实。** MSigDB 官方许可页写明 v6.0–v7.5.1 与 v2022.1 及以上适用
**CC BY 4.0**（<https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp>），
版权人 "Broad Institute, Inc., Massachusetts Institute of Technology, and Regents of the University of California"。
使用时需署名；Hallmark（MH）集合不在 KEGG MEDICUS 的附加限制内，但本轮未逐个基因集核对。

### 6.2 文件清单（4 个，全部入库）

逐文件的 sha256、字节数、实际使用的下载源记录在
[`omicsflow/datasets/demo_registry.json`](../omicsflow/datasets/demo_registry.json)。

| 角色 | 文件 | 字节 | 说明 |
|---|---|---|---|
| 样本表 | `SRP254919.samplesheet.csv` | 8,420 | 6 行；分组列 `treatment`（`mCherry` / `hND6`），批次列 `sample_number`（`sample1`–`sample3`） |
| 计数矩阵 | `SRP254919.salmon.merged.gene_counts.top1000cov.tsv` | 48,157 | 1,000 个基因 × 6 个样本；列 `gene_id`、`gene_name`、`SRX8042381`–`SRX8042386` |
| 对比定义 | `SRP254919.contrasts.yaml` | 226 | 2 个对比，第 2 个带 `blocking_factors: ["sample_number"]` |
| 基因集 | `mh.all.v2022.1.Mm.symbols.gmt` | 47,905 | 50 个 Hallmark 基因集，小鼠 symbol |

体积都在 2 MB 以内，直接入库；不需要运行时下载。

**这套数据的局限**：矩阵是"覆盖度前 1000 个基因"的子集（文件名 `top1000cov`），
上游 `test` profile 里的基因长度是伪造的（`spoofed_lengths`）。所以它适合演示流程与图表，
**不适合据此下生物学结论**。

### 6.3 重新生成与校验

```bash
python3 -I omicsflow/datasets/fetch_demo_data.py          # 默认写入 omicsflow/datasets/demo/
```

- 同样的回退顺序：`raw.githubusercontent.com`（最多 2 次）→ `cdn.jsdelivr.net`（最多 3 次）。
- 本次（2026-12-13 16:08 +0800）实际结果：4 个文件全部成功，6 次尝试中 2 次失败
  （都是 `raw.githubusercontent.com` 读超时），样本表由 jsDelivr 提供，其余 3 个由 raw 提供。
- 校验：`shasum -a 256 omicsflow/datasets/demo/*` 与 `demo_registry.json` 的 `sha256` 逐个一致（4/4）。
