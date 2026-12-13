# OmicsFlow

**One command turns a bulk RNA-seq count matrix into a delivery-ready result package**: numbered
folders, a readme with checksums in every folder, a static folder-tree page, and a single-file
Chinese report — no Docker required.

```bash
uv venv --python 3.13 .venv                                  # 1. create the environment
uv pip install --python .venv/bin/python -e .                # 2. install (pinned in pyproject.toml)
.venv/bin/omicsflow demo --out deliverables/demo              # 3. data -> design -> DE -> GSEA -> package -> report
```

That third command prints one line per step and ends with the delivery tree:

```
[1/7] 演示数据 … 完成（耗时 0.00 秒）；4 个文件校验通过（SRP254919）
[2/7] 实验设计 … 完成（耗时 0.00 秒）；6 个样本，1 个对比（hND6 vs mCherry）
[3/7] 差异分析 … 完成（耗时 2.29 秒）；pydeseq2 0.7.0，1000 个基因，显著 5 个（padj < 0.1）
[4/7] 基因集富集 … 完成（耗时 0.12 秒）；检验 3 个基因集，FDR < 0.25 的 1 个
[5/7] 交付目录 … 完成（耗时 0.00 秒）；deliverables/demo，共 14 个文件
[6/7] 中文报告 … 完成（耗时 0.02 秒）；6.Report/report.html（345.6 KB）
[7/7] 目录树与校验 … 完成（耗时 0.00 秒）；每级 readme.txt 含逐文件 sha256
```

The package it writes (real output; 24 files on disk = 14 result files + 7 `readme.txt`
+ `delivery.json` + `result_tree.html`, 1.0 MB):

```
demo/
├── 0.SupFile/  补充文件（3 个文件，593 B）
│     inputs/contrasts.yaml        对比定义（与 nf-core/differentialabundance 同形）
│     inputs/design.yaml           实验设计声明
│     inputs/observations.tsv      样本信息表（按样本 ID 去重）
│     readme.txt
├── 1.QC/  质控（0 个文件，0 B）           ← 演示包没有上游质控结果，见 "Limits"
├── 2.Mapping/  比对（0 个文件，0 B）
├── 3.Quant/  定量（0 个文件，0 B）
├── 4.Differential/  差异分析（8 个文件，612.8 KB）
│     differential/treatment_mCherry_hND6.tsv   gene_id … padj（1,000 行）
│     engine.json                               引擎、参数、输入输出校验值
│     normalised_counts.tsv, vst_counts.tsv
│     plots/  pca.png · sample_distance.png · volcano.png · ma.png
│     readme.txt
├── 5.Enrichment/  富集（3 个文件，21.7 KB）
│     enrichment/treatment_mCherry_hND6_gsea.tsv, enrichment.json, plots/…_enrichment.png
│     readme.txt
├── 6.Report/  报告（1 个文件，345.6 KB）
│     report.html                               单文件，图片 base64 内嵌，零外链
│     readme.txt
├── result_tree.html                            可折叠的目录树页面
└── delivery.json                               机器可读的清单：每级目录、文件数、字节数
```

![Report, page 1](docs/images/report_1.png)

More of the report: [volcano, top genes, PCA](docs/images/report_2.png) ·
[enrichment & methods](docs/images/report_3.png) ·
[reproducibility record](docs/images/report_4.png).

中文说明见 [README.zh-CN.md](README.zh-CN.md)。

## What is actually verified

| Item | Status | Evidence |
|---|---|---|
| `nf-core/rnaseq` 3.28.0 runs on Apple Silicon with native arm64 images | **实测** | 3 successful runs; 26 arm64 + 3 amd64 images; see [docs/BENCHMARK_DAY1.md](docs/BENCHMARK_DAY1.md) |
| Fastest end-to-end upstream run with images and data already local | **实测** | 4m50s wall clock, 234 tasks, 0 failed |
| Output size of one complete upstream run on the test data | **实测** | 69 MB `pipeline_out` (1,047 files) |
| Container image footprint of the full rnaseq set | **实测** | 29 images, 28.35 GB on disk inside a 40 GiB VM |
| `omicsflow demo` end to end from a clean clone with the three commands above | **实测** | 7 steps, 14 files in the package, 51 unit tests pass |
| Differential expression (PyDESeq2 0.7.0) on the demo matrix | **实测** | 1,000 genes × 6 samples, 5 significant (padj < 0.1), 2.3 s |
| Offline gene-set enrichment (gseapy 1.3.2 prerank, local GMT) | **实测** | 3 of 50 gene sets tested, 1 with FDR < 0.25, 0.12 s, sockets blocked |
| Delivery mapping rules against the real Day-1 `pipeline_out` | **实测** | 1,047 files classified, 0 unmapped (read-only check) |
| Delivery mapping rules against a synthetic fixture (copy path) | **实测** | `tests/fixtures/rnaseq_day1/`: 1.QC 10 / 2.Mapping 5 / 3.Quant 9 / 0.SupFile 3 |
| Single-file Chinese report | **实测** | 345.6 KB, 5 base64 images, 0 external references, checked screen by screen in headless Chrome |
| nf-core/differentialabundance as an alternative engine | **未运行** | needs Docker + amd64 images; `--engine da` refuses; gated (G2) |
| `work/` directory size of an upstream run | **未实测** | all Day 1 `work/` directories were deleted |
| Cold pull (all images from scratch) to a successful run | **未实测** | no Day 1 run was both cold and successful |
| "20 minutes" and "10 GB per run" claims | **未验证** | no measurement supports them |
| nf-prov provenance config | **未验证** | `workflows/config/provenance.config` is provided (BCO + Workflow Run RO-Crate, nf-prov 1.7.0); Nextflow 26.04.9 parses it without warnings and resolves the plugin, but it has never been applied to a real run (needs a full rnaseq re-run) |
| Continuous integration | **未验证** | no CI has been run |

## Architecture

```mermaid
flowchart TB
  subgraph L0["输入层（我们生成）"]
    D["design.yaml<br/>实验设计声明"]
    SS["samplesheet.csv<br/>样本表"]
    O["observations.tsv<br/>样本信息表"]
    CT["contrasts.yaml<br/>对比定义"]
    D --> O
    D --> CT
    SS --> O
  end

  subgraph L1["上游（借用）nf-core/rnaseq 3.28.0"]
    RN["比对 / 定量 / QC<br/>+ 自带 MultiQC"]
  end

  subgraph L2["下游（默认借用）PyDESeq2 0.7.0 + gseapy 1.3.2"]
    DE["DESeq2 差异分析<br/>本地 GMT 离线 GSEA"]
  end

  subgraph L2b["下游（可选，门 G2 之后）nf-core/differentialabundance 2.0.0"]
    DA["DESeq2 差异<br/>+ 本地 GSEA"]
  end

  subgraph L3["溯源（借用）"]
    PROV["nf-prov 1.7.x 插件<br/>BCO + Workflow Run RO-Crate"]
  end

  subgraph L4["我们自己的代码"]
    CLI["一键命令 omicsflow"]
    MAP["交付目录映射<br/>0.SupFile … 6.Report"]
    RD["每级 readme.txt"]
    TREE["result_tree.html"]
    ZH["中文报告层（Jinja2 单文件）"]
    STD["结果标准化接口<br/>计数矩阵 / 样本信息表 / 差异结果表"]
  end

  CLI --> RN
  CLI --> DE
  CLI -.->|"--engine da"| DA
  SS --> RN
  O --> DE
  CT --> DE
  RN -->|"salmon.merged.gene_counts_length_scaled.tsv"| DE
  RN --> MAP
  DE --> MAP
  DA --> MAP
  RN --> STD
  DE --> STD
  DA --> STD
  PROV -.->|"配置挂载，不改流程脚本"| RN
  PROV -.-> DA
  MAP --> RD
  RD --> TREE
  MAP --> ZH
```

The delivery and report layers only read the standardised result columns
(`gene_id, gene_name, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj`), so they do not care
which engine produced them. Design rationale: [docs/ARCHITECTURE_DRAFT.md](docs/ARCHITECTURE_DRAFT.md) §7.

## Built on

| Component | Version | Licence | Our role |
|---|---|---|---|
| [nf-core/rnaseq](https://github.com/nf-core/rnaseq) | 3.28.0 | MIT | upstream alignment / quantification / QC; we provide `scripts/nf`, `workflows/run_nfcore.sh` and resource caps only |
| [nf-core/differentialabundance](https://github.com/nf-core/differentialabundance) | 2.0.0 | MIT | optional engine, **not run yet**; we generate its three input files |
| [nf-prov](https://github.com/nextflow-io/nf-prov) | 1.7.0 | Apache-2.0 | provenance (BCO + Workflow Run RO-Crate); config only, end-to-end unverified |
| [PyDESeq2](https://github.com/scverse/PyDESeq2) | 0.7.0 | MIT | default differential expression engine |
| [gseapy](https://github.com/zqfang/GSEApy) | 1.3.2 | BSD-3-Clause | offline prerank GSEA against a local GMT |
| [Jinja2](https://github.com/pallets/jinja) | 3.1.6 | BSD-3-Clause | report and folder-tree templates |
| [matplotlib](https://github.com/matplotlib/matplotlib) | 3.11.2 | matplotlib licence | PCA, sample distance, volcano, MA, enrichment bar (colour-blind-safe Okabe-Ito palette) |
| MultiQC | 1.35 | GPL-3.0-or-later | only as the upstream rnaseq report; we do not copy or call it |
| Nextflow | 26.04.9 | Apache-2.0 | pipeline engine, pinned by `scripts/nf` |

**What we write ourselves** (about 2,300 lines, package plus report template): the `omicsflow` CLI
(`init` / `prepare` / `differential` / `enrichment` / `deliver` / `report` / `demo`), the
`design.yaml` questionnaire, the input generator with per-sample-ID de-duplication, the delivery
mapping to `0.SupFile … 6.Report`, the per-folder `readme.txt`, `result_tree.html`, and the Chinese
report layer. Full register with licences and checksums: [docs/THIRD_PARTY.md](docs/THIRD_PARTY.md);
why each component was chosen: [docs/research/BORROW_LIST_M1.md](docs/research/BORROW_LIST_M1.md).

## Limits — please read before using this

- **The upstream pipeline is only measured on the official yeast test profile** (124 genes, 5 samples,
  n=2/2/1) — enough to prove it runs, not enough for biology. A real human or mouse index needs more
  memory than this 16 GB laptop has.
- **The demo package has empty `1.QC`, `2.Mapping` and `3.Quant`**: the demo path starts from a count
  matrix, so there are no upstream files to map. The mapping rules were checked against the real
  Day-1 `pipeline_out` (read-only) and against a synthetic fixture; they have **not** been run on a
  real rnaseq output through `omicsflow deliver`.
- **The demo matrix is not a biological result.** It is the top-1000-coverage subset of a public
  mouse dataset (SRA SRP254919 / GEO GSE147920) taken from `nf-core/test-datasets`; the data's own
  licence could not be verified, so it is for demonstration only. Because it is length-scaled, the
  counts are rounded before the analysis (790 of 6,000 cells were non-integer) — the same thing the
  nf-core `deseq2/differential` module does. With only 1,000 genes, 47 of the 50 Hallmark gene sets
  fall below `min_size = 10` and are not tested.
- **The report never writes a biological conclusion.** It states numbers and leaves a
  "请在此补充生物学解读" placeholder for the analyst. Table sorting is a few lines of inline JS that is
  self-contained but has not been clicked in a browser; the print stylesheet has not been checked
  against a PDF.
- **The nf-core/differentialabundance route is not implemented**: it needs Docker and amd64 images
  (28 GB for rnaseq; the DA set is amd64-only). `--engine da` refuses and tells you why.
- **Provenance (`workflows/config/provenance.config`) is provided but unverified**: it asks nf-prov 1.7.0 for a
  BCO and a Workflow Run RO-Crate. Nextflow 26.04.9 parses the file without warnings and resolves the pinned
  plugin, but no real run has used it — that needs the 28 GB rnaseq image set. Contact fields (agent,
  organization) are deliberately left out because they need personal data; supply them from an uncommitted
  override file.
- **No CI**, and no measurement supports the "20 minutes / 10 GB per run" figures from earlier notes.
- First run in a freshly created environment takes about 60 s (JIT and font caches); afterwards the
  demo takes about 3 s.

## Repository layout

```
omicsflow/                     the package: cli, inputs, engine, enrichment, plots, deliver, report, demo
  datasets/demo/               4 demo files (56.8 KB) + demo_registry.json with sha256
  datasets/fetch_demo_data.py  download the demo files from pinned commits
  templates/report.html.j2     single-file Chinese report template
tests/                         51 unit tests + fixtures (incl. a synthetic rnaseq_day1 tree)
scripts/precommit_check.py     pre-commit gate: no /Users/ paths, no e-mails, no tokens, no file > 2 MB
scripts/nf, scripts/summarise_run.py, workflows/   Day-1 upstream runner and configs
docs/ARCHITECTURE_DRAFT.md     architecture sketch and the §7 change (PyDESeq2 default, DA optional)
docs/BENCHMARK_DAY1.md         measured Day-1 numbers, including what could not be measured
docs/DATASETS.md               test data: source, licence, checksums
docs/THIRD_PARTY.md            every borrowed component, version, licence
docs/ROADMAP.md                scope, later lines, and what will not run on this machine
docs/research/                 borrow surveys
```

## Running the Day-1 upstream pieces

```bash
# 1. fetch and checksum the official test data (22 files, 30.6 MB, no containers involved)
python3 -I omicsflow/datasets/fetch_testdata.py .omicsflow/testdata

# 2. run the upstream pipeline and record timing, memory, images and trace
workflows/run_nfcore.sh my_label test,docker,arm64 \
  --input <samplesheet> --fasta <genome.fasta> --gtf <genes.gtf.gz> ...

# 3. summarise a run directory
python3 scripts/summarise_run.py runs/my_label
```

Notes:

- Step 2 pulls the full image set (about **28 GB inside the container VM**) if the images are not
  already present. Check free space first; the script refuses to start below 20 GiB of host free
  space and warns below 30 GiB.
- The script never starts, stops or modifies the container VM. If the colima profile is missing,
  it fails and tells you.
- A ready-made local samplesheet for the official test data is not committed: it contains
  machine-specific paths, so it is generated at run time instead.

## Environment this was measured on

Apple M5 (arm64), 16 GB RAM, macOS 27.2.1, colima profile `omicsflow` (8 CPUs, 8 GiB RAM, 40 GiB
disk, vz + Rosetta), Docker 29.10.1 client / 29.5.2 server, Java 26.0.1, Nextflow 26.04.9, R 4.6.1;
Python 3.13.9 in `.venv` for the OmicsFlow package. The container VM is small, so
`workflows/config/laptop_resources.config` caps nf-core's memory tiers at 6 GB; without it the
pipeline dies in `BBMAP_BBSPLIT`, which asks for a 12 GB Java heap.

## Licence

MIT, © 2026 Zhang Yuhang (张宇航). See [LICENSE](LICENSE).
