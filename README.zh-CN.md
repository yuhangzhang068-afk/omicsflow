# OmicsFlow（中文说明）

一条命令跑完 bulk RNA-seq，产出**可直接交付的结果包**：质控、比对、定量、差异分析、富集、图表、报告，
外加可复现记录；目录结构对齐测序服务交付习惯。

> **项目状态：早期。** 目前仓库里只有第 1 天探测的 M0 整理结果和一份下游借鉴调研，**还没有产品代码**。
> 真正跑通过的只有上游 `nf-core/rnaseq` 3.28.0 的官方 `test` profile。下面每一条都标了"实测 / 仅设计 / 未验证"。

## 已核实的事实

| 项 | 状态 | 依据 |
|---|---|---|
| `nf-core/rnaseq` 3.28.0 在 Apple Silicon 上用 arm64 原生镜像可跑通 | **实测** | 3 次成功运行；26 个 arm64 + 3 个 amd64 镜像，见 [docs/BENCHMARK_DAY1.md](docs/BENCHMARK_DAY1.md) |
| 镜像与数据都在本地时，最快的上游端到端耗时 | **实测** | 墙钟 4m50s，234 个任务，0 失败 |
| 一次完整上游运行的产出大小 | **实测** | `pipeline_out` 69 MB |
| rnaseq 全套镜像占用 | **实测** | 29 个镜像，虚拟机内 28.35 GB（虚拟机磁盘 40 GiB） |
| 单次运行 `work/` 目录大小 | **未实测** | 第 1 天的 `work/` 已全部删除 |
| 从零拉镜像到成功运行的耗时 | **未实测** | 第 1 天没有"既冷启动又成功"的运行 |
| "20 分钟""单次 10 GB"两个口径 | **未验证** | 目前没有测量支撑 |
| 差异分析、富集、交付包、报告、命令行 | **仅设计** | 方案见 [docs/research/DOWNSTREAM_SURVEY.md](docs/research/DOWNSTREAM_SURVEY.md) |
| 持续集成 | **未验证** | 没有跑过任何 CI |

## 与 nf-core 的关系

OmicsFlow 不重造 RNA-seq 分析。上游交给 [nf-core/rnaseq](https://github.com/nf-core/rnaseq)（MIT），
下游交给成熟且在维护的组件；我们自己的代码只做编排、标准化交付目录、中文报告层、可复现记录和一键命令。
感谢 nf-core 社区。测试数据的来源、许可证与校验值见 [docs/DATASETS.md](docs/DATASETS.md) 和
`omicsflow/datasets/registry.json`。

## 实测环境

Apple M5（arm64）、16 GB 内存、macOS 27.2.1；colima profile `omicsflow`（8 核、8 GiB、40 GiB 磁盘，vz + Rosetta）；
Docker client 29.10.1 / server 29.5.2；Java 26.0.1；Nextflow 26.04.9；R 4.6.1。
容器虚拟机很小，所以 `workflows/config/laptop_resources.config` 把 nf-core 的内存档位压到 6 GB；
不压的话流程会死在 `BBMAP_BBSPLIT`（它要 12 GB 的 Java 堆）。

## 运行第 1 天已有的两件事

```bash
# 1. 下载并校验官方测试数据（22 个文件，30.6 MB，不涉及容器）
python3 -I omicsflow/datasets/fetch_testdata.py .omicsflow/testdata

# 2. 跑上游流程，并记录耗时、内存、镜像与 trace
workflows/run_nfcore.sh my_label test,docker,arm64 \
  --input <samplesheet> --fasta <genome.fasta> --gtf <genes.gtf.gz> ...

# 3. 汇总一次运行
python3 scripts/summarise_run.py runs/my_label
```

注意：

- 第 2 步在镜像不在本地时会拉全套镜像（容器虚拟机内约 **28 GB**）。先查空闲空间：宿主机空闲低于 20 GiB 时脚本拒绝启动，
  低于 30 GiB 时告警。
- 脚本**不会**启动、停止或修改虚拟机；colima profile 不存在就报错提示。
- 官方测试数据的本地 samplesheet 不入库（它含本机路径），改为运行时生成。

## 演示数据的局限

官方 `test` profile 用的是 234 KB 的酿酒酵母染色体 I 参考，**只有 124 个注释基因**，5 个样本（n=2 / n=2 / n=1）。
它能证明流程跑得通，不足以展示差异分析与富集。用于展示下游的公开数据集正在选型，见调研文档。

## 许可证

MIT，© 2026 Zhang Yuhang（张宇航）。见 [LICENSE](LICENSE)。
