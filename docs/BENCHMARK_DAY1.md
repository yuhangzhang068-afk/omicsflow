# Day 1 实测记录（nf-core/rnaseq 3.28.0）

> 数据来源：`.omicsflow/spike_day1/`（本地，不入库）。所有数字取自
> `runs/*/timing.tsv`、`runs/*/trace.txt`、`runs/*/images_after_detail.tsv`、
> `runs/*/docker_df_*.txt`、`runs/*/mem_samples.tsv`、`env/environment.txt`，
> 由 `scripts/summarise_run.py` 汇总后抄录，未做任何估算或补齐。
> **取不到的数字一律写"未记录"或"未实测"，不填猜测值。**

## 1. 环境（取自 `env/environment.txt`，2026-12-13 00:13:19 +0800 快照）

| 项 | 值 |
|---|---|
| 机器 | Apple M5，arm64，logical_cores=10，RAM 17179869184 B（16 GiB） |
| 系统 | macOS 27.2.1（BuildVersion 26B131） |
| 磁盘 | size=460Gi，avail=44Gi（快照时刻） |
| colima | 0.10.3；profile `omicsflow` Running，aarch64，8 CPU，8GiB，40GiB，docker；profile `default` Stopped |
| Docker | client 29.10.1 / server 29.5.2，linux/arm64，ncpu=8，mem_total=8307470336，overlayfs，kernel 6.8.0-117-generic，Ubuntu 24.04.4 LTS |
| Rosetta（虚拟机内） | enabled |
| 虚拟机 DNS | nameserver 223.5.5.5 / 114.114.114.114 |
| Java | 26.0.1（2026-04-21） |
| Nextflow | 26.04.9（Groovy 4.0.31 on Java HotSpot 64-Bit Server VM 26.0.1） |
| R | 4.6.1（2026-06-24） |

## 2. 五次运行

命令形态（由 `run_pipeline.sh` 调用）：
`nf run nf-core/rnaseq -r 3.28.0 -profile test,docker,arm64 -c observability.config -c laptop_resources.config --outdir pipeline_out -w work -with-trace/-with-report/-with-timeline/-with-dag`

| 运行 | exit | 墙钟 | tasks / failed | 进程数 | 镜像 前→后（本次新增） | 结束后镜像占用 | 虚拟机内存峰值 | 单任务 peak_rss 峰值 |
|---|---|---|---|---|---|---|---|---|
| rnaseq_arm64_cold | 1 | 19m29s（1169 s） | 33 / 3 | 14 | 3→15（+12：10 arm64 + 2 amd64） | 15 个 / 17.81 GB | 615 MiB | 0.26 GB |
| rnaseq_arm64_run2 | 1 | 24m47s（1487 s） | 232 / 3 | 63 | 15→31（+16：15 arm64 + 1 amd64） | 31 个 / 39.91 GB | 1678 MiB | 2.00 GB |
| rnaseq_arm64_run3 | **0** | 11m54s（714 s） | 234 / 0 | 65 | 28→29（+1 arm64） | 29 个 / 28.35 GB | 1680 MiB | 1.90 GB |
| rnaseq_arm64_warm | 0 | 9m59s（599 s） | 234 / 0 | 65 | 29→29（+0） | 29 个 / 28.35 GB | 2500 MiB | 2.10 GB |
| rnaseq_arm64_warm_local | 0 | 4m50s（290 s） | 234 / 0 | 65 | 29→29（+0） | 29 个 / 28.35 GB | 2721 MiB | 2.00 GB |

补充：

- 所有任务的 realtime 之和（串行等价）：cold 1m51s、run2 8m49s、run3 6m03s、warm 6m43s、warm_local 8m46s。warm_local 墙钟最短而 realtime 之和最长，说明它靠 8 核并行压掉了时间。
- 虚拟机内存上限约 7922 MiB；五次运行峰值最高 2721 MiB（warm_local），内存不是瓶颈。
- 成功的三次运行任务数完全一致（234 tasks / 65 processes），可作为"同一输入同一流程"的对照基线。

## 3. 两次失败的原因（取自 `nextflow_stdout.log` 原文）

**cold（exit 1）——BBSplit 要 12 GB 堆，虚拟机给不出：**

```
ERROR ~ Error executing process > 'NFCORE_RNASEQ:PREPARE_GENOME_INDICES:BBMAP_BBSPLIT (null)'
  java -ea -Xmx12288M -Xms12288M -cp /opt/conda/opt/bbmap-39.18-0/current/ align2.BBSplitter ... build=1
  OpenJDK 64-Bit Server VM warning: INFO: os::commit_memory(0x0000000500000000, 12884901888, 0) failed; error='Not enough space' (errno=12)
  # There is insufficient memory for the Java Runtime Environment to continue.
```

nf-core 默认档位 `process_low` = 12 GB，本地执行器不强制内存，但 BBTools 按 `task.memory` 申请堆。`workflows/config/laptop_resources.config` 把各档位压到 ≤6 GB 后解决。

**run2（exit 1）——虚拟机磁盘写满：**

```
ERROR ~ Error executing process > 'NFCORE_RNASEQ:RNASEQ:QUANTIFY_BAM_SALMON:QUANT_TXIMPORT_SUMMARIZEDEXPERIMENT:SE_TRANSCRIPT_UNIFIED (all_samples)'
  Status: Downloaded newer image for community.wave.seqera.io/library/bioconductor-summarizedexperiment:1.32.0--46613863623c2e36
  Fatal error: cannot create 'R_TempDir'
```

run2 结束时虚拟机内镜像占用 **39.91 GB / 40 GiB 磁盘**（`docker_df_after.txt`），已经贴着磁盘上限。
注意这 39.91 GB 里混着 16S 探测遗留的镜像：cold 之前就有 `bioconductor-phyloseq:1.50.0`（amd64，1.91 GB），cold 期间又多了 `qiime2:2026.4`（amd64，9.83 GB）和 `bioconductor-treesummarizedexperiment:2.10.0`（amd64，1.82 GB）。这三个与 rnaseq 无关，run3 之前被清掉，所以成功运行是 29 个镜像 / 28.35 GB。

## 4. 镜像与架构

成功运行结束时的镜像集合（`runs/rnaseq_arm64_warm_local/images_after_detail.tsv`）：**29 个 = 26 个 arm64 原生 + 3 个 amd64**。

走 Rosetta 的 3 个 amd64 镜像（全部来自 quay.io/biocontainers）：

| 镜像 | 大小 |
|---|---|
| `quay.io/biocontainers/pigz:2.8` | 16.7 MB |
| `quay.io/biocontainers/seqtk:1.4--he4a0461_2` | 21.6 MB |
| `quay.io/biocontainers/barrnap:0.9--hdfd78af_4` | 320 MB |

其中 pigz 与 seqtk 在第一次运行之前就已存在（`cold/images_before.tsv`），属于 16S 探测阶段的遗留，不是 rnaseq 拉来的。

最大的 5 个 arm64 镜像（`env/rnaseq_images.tsv`）：qualimap 2.3（3.57 GB）、bioconductor-tximeta_jq（3.32 GB）、r-base_r-optparse_r-ggplot2_r-rcolorbrewer_pruned（2.99 GB）、rseqc_r-base（2.92 GB）、picard 3.5.0（2.9 GB）。

**结论：rnaseq 在 arm64 原生镜像下可跑通，Rosetta 只用于上述 3 个没有 arm64 版本的镜像。**

镜像占用口径（三种数字，别混用）：

- `docker system df` 报告的镜像总占用：**28.35 GB**（可回收 27.65 GB，98%）。这是磁盘上的真实占用。
- 逐镜像 `Size` 相加：**30.88 GB**。共享层被重复计数，只用于看单镜像量级。
- 压缩下载量：**未实测**。本记录无法给出，因此"重拉约 10 GB"这类说法目前没有实测依据。

## 5. 磁盘与时间：哪些有实测、哪些没有

有实测：

- 单次成功运行的**产出目录** `pipeline_out` = **69 MB**（run3 / warm / warm_local 一致；run2 残缺 44 MB，cold 8.1 MB）。
- 成功运行后虚拟机内镜像占用 28.35 GB（见上）。
- 虚拟机磁盘 40 GiB，run2 在 39.91 GB 镜像时写满。

没有实测（不要当成已知数）：

- **`work/` 目录大小：未实测。** 五次运行的 `work/` 都已被删除，`runs/` 下不存在任何 `work/` 目录。因此"单次运行产出 + work 约 10 GB"这一口径**没有实测依据**；目前只能确认产出 69 MB。
- **宿主机空闲的前后变化：未记录。** 这五次运行用的脚本版本还没有写 `host_free_gib_before/after` 字段，`runs/*/timing.tsv` 里没有这两项（现版本 `workflows/run_nfcore.sh` 已补上）。
- **真正的"冷启动（拉全套镜像）到成功"墙钟：未实测。** HANDOFF 把 run3 记为"首次成功（含镜像拉取）"，但 `run3` 只新增 1 个镜像（2.1 GB），镜像其实是在 cold（+12）和 run2（+16）两次失败里拉完的。没有任何一次运行同时满足"镜像从零开始"且"跑成功"。
- **20 分钟口径：未验证。** 目前实测的最快端到端是 warm_local 的 4m50s（镜像与测试数据都在本地），且不含下游差异分析、交付包与报告。

宿主机空闲的其它记录点（供对照）：环境快照 44 GiB（2026-12-13 00:13）；M0 期间实测 49.84 GiB（`df -k`，2026-12-13）。

## 6. 测试数据实际是什么（解释上面的数字时必须记住）

- 参考序列是**酿酒酵母染色体 I**：`genome.fasta` 234 KB，`genes_with_empty_tid.gtf.gz` 里有 124 个 `gene_id`。
- 样本 5 个（技术重复已由流程合并）：WT_REP1、WT_REP2、RAP1_UNINDUCED_REP1、RAP1_UNINDUCED_REP2、RAP1_IAA_30M_REP1 —— 即 **n=2 / n=2 / n=1**。
- 合并基因计数矩阵 125 行（含 `Gfp_transgene_gene`）；每样本总计数 3.9 万–7.9 万，非零基因 85–94 个；STAR 比对率 91–98%（`multiqc/star_salmon/multiqc_report_data/star_summary_table.txt`）。
- 原始数据来源：GEO **GSE110004**，*Repression of Divergent Noncoding Transcription by a Sequence-Specific Transcription Factor*，Saccharomyces cerevisiae（经 NCBI E-utilities 查询确认）。

这套数据足以证明"流程能跑通"，**不足以展示差异分析与富集**：只有 124 个基因，组间最多 2 vs 2，且有一个组 n=1。

## 7. 网络

- 测试数据下载（`testdata.log`，成功那次）：30 次尝试，0 次失败，全部由 `raw.githubusercontent.com` 提供，未用到 jsDelivr 备用源。
- 早期一次失败（`prepull/fetch_testdata.log`）：把 samplesheet 整行当成路径去下载，返回 `HTTP Error 404: Not Found`；随后修了正则。
- 镜像拉取：全部来自 `quay.io` 与 `community.wave.seqera.io`（Docker Hub 被拦，本记录中未出现 Docker Hub 镜像）。DNS 走虚拟机内 `/etc/resolv.conf` 的 223.5.5.5 / 114.114.114.114。
