# OmicsFlow

**One command turns a bulk RNA-seq count matrix into a delivery-ready result package**: numbered
folders, a readme with checksums in every folder, a static folder-tree page, and a single-file
Chinese report — no Docker required.

```bash
uv venv --python 3.13 .venv                                  # 1. create the environment
uv pip install --python .venv/bin/python -e .                # 2. install (pinned in pyproject.toml)
.venv/bin/omicsflow demo --out deliverables/demo              # 3. data -> design -> DE -> GSEA -> package -> report
```

Delivery packages from a matrix and a sample sheet (RNA-seq counts or a 16S feature table):

```bash
omicsflow deliver --matrix counts.tsv --metadata samplesheet.csv --group-column treatment --reference Control --out deliverables/rna_run
omicsflow amplicon --deliver --table table.tsv --observations obs.tsv --taxonomy taxonomy.tsv --reference AFR --target AAM --out deliverables/16s_run
omicsflow joint --raw-dir raw_data --out deliverables/joint_run   # bulk + single-cell joint analysis (analysis environment and R packages)
python scripts/accept_t1.py      # acceptance run of all three paths on public data
```

Each package has numbered folders with guides, a Chinese report, a numeric-check record and
`MD5.txt` (`md5sum -c MD5.txt`). `repro/run.sh` reruns the analysis from the bundled inputs.
A rework with a different comparison goes to a new directory and leaves the first package untouched.
The joint package does not redistribute raw data: fetch it with `01.RawData/fetch_data.py`, then run
`bash repro/run.sh <raw_data_dir>`; pass `--reference T2D` to flip the comparison.

From a clean clone, `./scripts/bootstrap.sh` restores the whole environment in one command:
`.venv` from `requirements.lock` (every package pinned with a sha256, `--require-hashes`) plus the
R library from `renv.lock` into a project-local `.Rlibrary` (see `docs/ENVIRONMENT.md`).

Since 0.2.0 there is also a project layer on top of the same steps
(see [CHANGELOG.md](CHANGELOG.md) for the full list):

```bash
omicsflow project init --dir proj --counts counts.tsv --samplesheet samplesheet.csv --yes
omicsflow validate --dir proj              # every input problem at once, coded errors/warnings
omicsflow project run --dir proj           # project.yaml -> work/ -> results/ -> run_manifest.json
omicsflow project run --dir proj --resume  # skip stages whose fingerprint and outputs are unchanged
omicsflow project status --dir proj        # checkpoint state per stage (missing / current / stale)
omicsflow serve --project proj             # optional read-only API on 127.0.0.1: /health /version /validate /status /manifest
omicsflow version --json                   # version, Python, platform

# Expansions (0.2.0, all local; optional R only for consistency / amplicon DA)
omicsflow amplicon --table table.tsv --observations obs.tsv --out amplicon_out --skip-da
omicsflow metabolomics --table quant.tsv --observations obs.tsv --out meta_out
omicsflow report --package deliverables/demo --lang zh|en|both
omicsflow templates --out deliverables/templates        # intake/scope/manifest/change/destruction templates
omicsflow quote --samples 24 --analyses rnaseq,enrichment          # draft quote from configurable rates
omicsflow offline-check --out .cache/offline_check      # demo with Python sockets blocked + static audit
omicsflow gate --registry datasets/gate_registry.json --out .cache/gate --report-dir .  # public dataset gate
```

**Public dataset gate (0.3.0)**: `omicsflow gate` runs the pre-registered public datasets in `datasets/gate_registry.json`: the 0.2.0 datasets (bulk RNA-seq, 16S, metabolomics) plus six T7/T8 datasets (single-cell `sc_simulated` / `sc_pbmc3k` / `sc_pbmc_multi`, spatial `sp_simulated` / `sp_dlpfc` / `sp_mouse_brain`), for **10 datasets total**. Each runs input validation → QC → analysis → numbered delivery package → bilingual report → agent-crosscheck numeric verification → independent R reference comparison → two-run reproducibility → time/memory budget. Results and pre-registered deviations are reported honestly in `gate_report.md` and `docs/GATE_REPORT.md`; the pre-registered manifest is `datasets/gate_registry.json`. `benchmark_pack/` carries reproducible prompts/fixtures.

Release steps (version is defined once, in `omicsflow/__init__.py`) are in
[docs/RELEASE.md](docs/RELEASE.md) and checked by `scripts/release_check.py`.

That third command prints one line per step, then the delivery tree, then — if
[agent-crosscheck](https://github.com/yuhangzhang068-afk/agent-crosscheck) happens to be cloned
under `.cache/vendor/` — a numeric self-check of the report (see
[Self-check](#self-check-the-report-is-checked-against-its-own-data)); without it that last step
prints one line and is skipped:

```
[1/8] 演示数据 … 完成（耗时 0.00 秒）；4 个文件校验通过（SRP254919）
[2/8] 实验设计 … 完成（耗时 0.00 秒）；6 个样本，1 个对比（hND6 vs mCherry）
[3/8] 差异分析 … 完成（耗时 4.73 秒）；pydeseq2 0.7.0，1000 个基因，显著 5 个（padj < 0.1）
[4/8] 基因集富集 … 完成（耗时 0.14 秒）；检验 3 个基因集，FDR < 0.25 的 1 个
[5/8] 交付目录 … 完成（耗时 0.01 秒）；deliverables/demo，共 15 个文件
[6/8] 中文报告 … 完成（耗时 0.02 秒）；6.Report/report.html（454.6 KB）
[7/8] 目录树与校验 … 完成（耗时 0.00 秒）；每级 readme.txt 含逐文件 sha256
[8/8] 数值核对 … 完成（耗时 0.13 秒）；24/24 VERIFIED，0 REFUTED，0 UNVERIFIABLE，0 INVALID；启发式基线 0 条发现；报告已重新渲染
```

The package it writes (real output; 33 files on disk = 24 result files + 7 `readme.txt`
+ `delivery.json` + `result_tree.html`, about 1.3 MB):

```
demo/
├── 0.SupFile/  补充文件（11 个文件，157.5 KB）
│     inputs/contrasts.yaml        对比定义（与 nf-core/differentialabundance 同形）
│     inputs/design.yaml           实验设计声明
│     inputs/observations.tsv      样本信息表（按样本 ID 去重）
│     crosscheck_pack/             数值核对包：report.md · claims.json · manifest.json · data/*.csv
│     crosscheck_pack/verify_report.json, heuristic_report.json   crosscheck 自己写的两份报告
│     crosscheck_run.json          这一步是否运行、工具版本与提交哈希、退出码
│     readme.txt
├── 1.QC/  质控（0 个文件，0 B）           ← 演示包没有上游质控结果，见 "Limits"
├── 2.Mapping/  比对（0 个文件，0 B）
├── 3.Quant/  定量（0 个文件，0 B）
├── 4.Differential/  差异分析（9 个文件，692.8 KB）
│     differential/treatment_mCherry_hND6.tsv   gene_id … padj（1,000 行）
│     engine.json                               引擎、参数、输入输出校验值
│     normalised_counts.tsv, vst_counts.tsv
│     plots/  pca.png · sample_distance.png · volcano.png · ma.png · top_genes_heatmap.png
│     readme.txt
├── 5.Enrichment/  富集（3 个文件，21.6 KB）
│     enrichment/treatment_mCherry_hND6_gsea.tsv, enrichment.json, plots/…_enrichment.png
│     readme.txt
├── 6.Report/  报告（1 个文件，454.6 KB）
│     report.html                               单文件，图片 base64 内嵌，零外链
│     readme.txt
├── result_tree.html                            可折叠的目录树页面
└── delivery.json                               机器可读的清单：每级目录、文件数、字节数
```

![Report, page 1](docs/images/report_1.png)

More of the report: [volcano, top genes, PCA](docs/images/report_2.png) ·
[enrichment & methods](docs/images/report_3.png) ·
[reproducibility record, numeric self-check](docs/images/report_4.png).

中文说明见 [README.zh-CN.md](README.zh-CN.md)。

## What is actually verified

| Item | Status | Evidence |
|---|---|---|
| `nf-core/rnaseq` 3.28.0 runs on Apple Silicon with native arm64 images | **实测** | 3 successful runs; 26 arm64 + 3 amd64 images; see [docs/BENCHMARK_DAY1.md](docs/BENCHMARK_DAY1.md) |
| Fastest end-to-end upstream run with images and data already local | **实测** | 4m50s wall clock, 234 tasks, 0 failed |
| Output size of one complete upstream run on the test data | **实测** | 69 MB `pipeline_out` (1,047 files) |
| Container image footprint of the full rnaseq set | **实测** | 29 images, 28.35 GB on disk inside a 40 GiB VM |
| `omicsflow demo` end to end from a clean clone with the three commands above | **实测** | 8 steps, 33 files in the package, 95 unit tests pass (2 skipped: they need agent-crosscheck cloned under `.cache/vendor/`) |
| Report numbers against the package data, checked by agent-crosscheck 0.1.0 | **实测** | 24/24 VERIFIED, exit 0; after tampering two files: 2 REFUTED + 1 UNVERIFIABLE, exit 1 (`scripts/tamper_demo.sh`) |
| Differential expression (PyDESeq2 0.7.0) on the demo matrix | **实测** | 1,000 genes × 6 samples, 5 significant (padj < 0.1), 2.3 s |
| Offline gene-set enrichment (gseapy 1.3.2 prerank, local GMT) | **实测** | 3 of 50 gene sets tested, 1 with FDR < 0.25, 0.12 s, sockets blocked |
| Delivery mapping rules against the real Day-1 `pipeline_out` | **实测** | 1,047 files classified, 0 unmapped (read-only check) |
| Delivery mapping rules against a synthetic fixture (copy path) | **实测** | `tests/fixtures/rnaseq_day1/`: 1.QC 10 / 2.Mapping 5 / 3.Quant 9 / 0.SupFile 3 |
| Single-file Chinese report | **实测** | 454.6 KB, 6 base64 images (the top-gene heatmap is the sixth), 0 external references, checked screen by screen in headless Chrome |
| The same pipeline on a full-gene matrix | **实测** | 52,636 genes × 12 samples (featureCounts matrix from `nf-core/test-datasets`): 16.06 / 16.67 s end to end, peak RSS ≈1.74 / 1.77 GiB, 45 significant genes, all 50 gene sets tested, 518.9 KB report, crosscheck 24/24 VERIFIED; see [docs/BENCHMARK_SCALE.md](docs/BENCHMARK_SCALE.md) |
| Opening the full-gene report | **实测** | headless Chrome full-page render 0.48–0.70 s; the report embeds only the top-20 gene table and links to the full tsv (65 `<tr>` on the page) |
| A covariate in the design (`covariates:` in `design.yaml`) | **实测** | 12 WT samples with the recorded `time` (1H/16H) as a covariate: engine formula `~ time + treatment`, 24/24 VERIFIED, 15.69 s; the number of significant genes goes from 45 to 949 once `time` is in the model, see [docs/BENCHMARK_SCALE.md](docs/BENCHMARK_SCALE.md) §8 |
| Human Hallmark gene sets (`--organism human`, MSigDB h.all 2023.2.Hs, CC BY 4.0) | **未验证** | file checksum and gene-set count checked; the enrichment ran only on a synthetic human-symbol ranking, never on real human data |
| All 24 samples, the genotype contrast, batch (b1/b2/b3) as a covariate, two or more covariates | **未验证** | only 12 WT samples, one treatment contrast and one covariate were run |
| Licence of the underlying experimental data used for the scale run | **未核实** | the file ships with `nf-core/test-datasets` under MIT; the origin and licence of the original data are not stated (registered in `omicsflow/datasets/scale_registry.json`) |
| nf-core/differentialabundance as an alternative engine | **未运行** | needs Docker + amd64 images; `--engine da` refuses; gated (G2) |
| `work/` directory size of an upstream run | **未实测** | all Day 1 `work/` directories were deleted |
| Cold pull (all images from scratch) to a successful run | **未实测** | no Day 1 run was both cold and successful |
| "20 minutes" and "10 GB per run" claims | **未验证** | no measurement supports them |
| nf-prov provenance config | **未验证** | `workflows/config/provenance.config` is provided (BCO + Workflow Run RO-Crate, nf-prov 1.7.0); Nextflow 26.04.9 parses it without warnings and resolves the plugin, but it has never been applied to a real run (needs a full rnaseq re-run) |
| Continuous integration | **未验证** | no CI has been run |

## Self-check: the report is checked against its own data

Step 8 of `omicsflow demo` writes a **crosscheck pack** beside the report and hands it to
[agent-crosscheck](https://github.com/yuhangzhang068-afk/agent-crosscheck) 0.1.0 (MIT, pure
standard library, written by the same author). crosscheck is **optional**: OmicsFlow never imports
it and does not need it — when it is not there the step prints one line, the report says
"未运行", and the command still exits 0.

```mermaid
flowchart LR
  A["OmicsFlow demo"] --> B["6.Report/report.html<br/>给人看的中文报告"]
  A --> C["0.SupFile/crosscheck_pack/<br/>report.md · claims.json · manifest.json · data/*.csv"]
  C --> D["agent-crosscheck verify<br/>确定性核对"]
  D --> E["verify_report.json<br/>+ 报告第 7 节 数值核对"]
  C --> F["heuristic-baseline<br/>规则程序，不是 AI"]
  F --> E
```

What the pack holds (real, from `deliverables/demo`): `report.md` with 11 one-line sentences that
contain numbers; `claims.json` with 24 claims — each sentence has one claim against the data
(`sample_n`, `csv_shape`, `csv_cell`) and one against the text (`text_number`), plus two `file_hash`
claims over the two CSV files; and `data/samples.csv` + `data/differential.csv`, a cell-for-cell
copy of the package's own tables. Every `expected` / `value` is read from the same variables that
render `report.html`; none of them is typed in by hand.

Enable it by cloning crosscheck where OmicsFlow looks for it (`CROSSCHECK_DIR` also works):

```bash
git clone --depth 1 https://github.com/yuhangzhang068-afk/agent-crosscheck .cache/vendor/agent-crosscheck
.venv/bin/omicsflow demo --out deliverables/demo
```

```
[8/8] 数值核对 … 完成（耗时 0.15 秒）；24/24 VERIFIED，0 REFUTED，0 UNVERIFIABLE，0 INVALID；启发式基线 0 条发现；报告已重新渲染
```

### What it catches

`scripts/tamper_demo.sh` copies the package into `.cache/tamper_demo/`, changes one number in
`report.md` and one value in `data/differential.csv`, and verifies again. Real output, not edited:

```
== 工具 ==
crosscheck 0.1.0

== 1. 未改动的副本（verify 的 24 行逐条结果只留最后一行汇总） ==
24/24 VERIFIED, 0 REFUTED, 0 UNVERIFIABLE, 0 INVALID
（crosscheck verify 退出码 0）

== 2. 改动两处（各一处；改哪里由 claims.json 决定，不写死） ==
report.md（C004）："共 6 个样本" → "共 8 个样本"
data/differential.csv（C015）：gene_id=ENSMUSG00000076613 的 log2FoldChange 10.91085169648322 → 11.91085169648322

== 3. 改动后再核对（完整输出） ==
✓ C001 file_hash VERIFIED
✗ C002 file_hash REFUTED  expected='b99613c4917fa632b9006da2cd8ca734dfd00bb4d812820077f8a46a1dfe04b3' actual='8bc04e92db69c7e9b09cc42d085ba7ed05d07cb28c6cafd6b25a40ccd2d41a90'  (sha256 differs)
✓ C003 sample_n VERIFIED
? C004 text_number UNVERIFIABLE  expected=6 actual=None  (quote not found)
✓ C005 sample_n VERIFIED
✓ C006 text_number VERIFIED
✓ C007 sample_n VERIFIED
✓ C008 text_number VERIFIED
✓ C009 csv_shape VERIFIED
✓ C010 text_number VERIFIED
✓ C011 csv_shape VERIFIED
✓ C012 text_number VERIFIED
✓ C013 sample_n VERIFIED
✓ C014 text_number VERIFIED
✗ C015 csv_cell REFUTED  expected=10.91085169648322 actual=11.91085169648322  (value differs)
✓ C016 text_number VERIFIED
✓ C017 csv_cell VERIFIED
✓ C018 text_number VERIFIED
✓ C019 csv_cell VERIFIED
✓ C020 text_number VERIFIED
✓ C021 csv_cell VERIFIED
✓ C022 text_number VERIFIED
✓ C023 csv_cell VERIFIED
✓ C024 text_number VERIFIED
21/24 VERIFIED, 2 REFUTED, 1 UNVERIFIABLE, 0 INVALID
（crosscheck verify 退出码 1）

== 4. 同一份被改的包跑 heuristic-baseline（规则程序，不是 AI） ==
heuristic-baseline (rule program, not an AI)
0 finding(s)
（crosscheck heuristic-baseline 退出码 0）
```

Read it as: the sentence about the sample count no longer exists, so its text claim is
**UNVERIFIABLE** — crosscheck does not guess; the tampered CSV cell no longer matches its claim and
the file no longer matches its hash, so both are **REFUTED**. The other 21 claims still hold, which
is the point: it says *which* statement stopped matching *which* file.

### What it does not show

- It checks that the numbers in the report agree with the data files. It does **not** show that the
  analysis method is correct, and it does **not** support any biological conclusion.
- crosscheck has been run on this one pipeline's output and nowhere else; it is not a broadly
  validated tool.
- `heuristic-baseline` is a rule program (causal words, direction words) and does not look at
  numbers: the tampered pack above still gives `0 finding(s)`.
- The pack covers the first contrast only, and uses five of the six primitives
  (`csv_column_mean` is unused because the report makes no "mean" statement).
- crosscheck's two reports are written **inside** the pack, so replaying `verify` later reports a
  different `pack_sha256` (v0.1 hashes every file in the pack and does not check `manifest.json`).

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
| [agent-crosscheck](https://github.com/yuhangzhang068-afk/agent-crosscheck) | 0.1.0 (`e1e451b`) | MIT | optional step 8: verifies the report's numbers against the package data; run as a subprocess, never imported, not vendored |
| [matplotlib](https://github.com/matplotlib/matplotlib) | 3.11.2 | matplotlib licence | PCA, sample distance, volcano, MA, enrichment bar (colour-blind-safe Okabe-Ito palette) |
| MultiQC | 1.35 | GPL-3.0-or-later | only as the upstream rnaseq report; we do not copy or call it |
| Nextflow | 26.04.9 | Apache-2.0 | pipeline engine, pinned by `scripts/nf` |

**What we write ourselves** (about 2,700 lines, package plus report template): the `omicsflow` CLI
(`init` / `prepare` / `differential` / `enrichment` / `deliver` / `report` / `demo`), the
`design.yaml` questionnaire, the input generator with per-sample-ID de-duplication, the delivery
mapping to `0.SupFile … 6.Report`, the per-folder `readme.txt`, `result_tree.html`, the Chinese
report layer, and the crosscheck pack generator (`claims_pack.py`) with its optional caller
(`crosscheck.py`). Full register with licences and checksums: [docs/THIRD_PARTY.md](docs/THIRD_PARTY.md);
why each component was chosen: [docs/research/BORROW_LIST_M1.md](docs/research/BORROW_LIST_M1.md).

## How this was built

Built with AI coding agents under human direction, and its report checks itself.

- **Direction.** The requirements, the architecture and every decision to publish are the
  author's. A one-page fusion architecture (what is borrowed, what is filled in, what is
  written from scratch) was approved before any code was written.
- **Execution.** Doubao and Qoder worked from written step lists with an acceptance command per
  step; Claude Code planned the steps and reviewed the results. The `Co-Authored-By` trailer
  on each commit names the agent that wrote it.
- **Borrow first.** Each feature step began with a search of existing open-source tools; the
  candidate tables, licences and reasons for each choice are in
  [`docs/research/BORROW_LOG.md`](docs/research/BORROW_LOG.md).
- **Independent verification.** Before every push the tests and the demo were re-run in a clean
  clone by an agent other than the one that wrote the code, and CI now repeats them. The
  numbers in the generated report are re-computed from the data by
  [agent-crosscheck](https://github.com/yuhangzhang068-afk/agent-crosscheck). What was not run
  is listed under "What is actually verified" as not verified.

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
  fall below `min_size = 10` and are not tested; on the full-gene scale run all 50 were tested
  (see [docs/BENCHMARK_SCALE.md](docs/BENCHMARK_SCALE.md)).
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
- **Demo data licence is not verified** (see `docs/LICENCE_AUDIT.md` §5): it is for evaluation only and
  is not a commercial redistribution asset; production runs use the customer's own authorised data.
- **The numeric self-check is narrow on purpose** — see
  [Self-check](#self-check-the-report-is-checked-against-its-own-data): agreement between report
  numbers and data files, nothing about method or biology, and crosscheck itself has only been
  exercised on this one pipeline's output.
- **No measurement supports** the "20 minutes / 10 GB per run" figures from earlier notes. CI
  (`.github/workflows/ci.yml`) runs the pre-commit gate, golden regression fixtures, all unit tests
  and the demo numeric self-check on pushes and pull requests; see `docs/GOLDEN_TESTS.md`,
  `docs/FUZZ_TESTING.md`, `docs/PERFORMANCE_BUDGET.md`, `docs/LICENCE_AUDIT.md` and
  `docs/COMMERCIAL_BOUNDARY.md` and `docs/GATE.md` / `docs/CLIENT_DRILL.md` for the commercial-grade checks and public-dataset gate added in 0.2.0.
- First run in a freshly created environment takes about 60 s (JIT and font caches); afterwards the
  demo takes about 3 s.

## Repository layout

```
omicsflow/                     the package: cli, inputs, engine, enrichment, plots, deliver, report, demo
  datasets/demo/               4 demo files (56.8 KB) + demo_registry.json with sha256
  datasets/fetch_demo_data.py  download the demo files from pinned commits
  templates/report.html.j2     single-file Chinese report template
  templates/report_en.html.j2  single-file English report template
tests/                         unit, golden, fuzz tests + fixtures (incl. synthetic rnaseq_day1 tree)
scripts/precommit_check.py     pre-commit gate: no /Users/ paths, no e-mails, no tokens, no file > 2 MB
scripts/make_golden.py         regenerate synthetic golden fixtures
scripts/tamper_demo.sh         tamper demo: what crosscheck catches when report and data disagree
scripts/nf, scripts/summarise_run.py, workflows/   Day-1 upstream runner and configs
docs/ARCHITECTURE_DRAFT.md     architecture sketch and the §7 change (PyDESeq2 default, DA optional)
docs/BENCHMARK_DAY1.md         measured Day-1 numbers, including what could not be measured
docs/DATASETS.md               test data: source, licence, checksums
docs/THIRD_PARTY.md            every borrowed component, version, licence
docs/LICENCE_AUDIT.md          commercial-use / redistribution licence matrix
docs/COMMERCIAL_BOUNDARY.md    ownership, open-source core vs paid services, risk notes
docs/DISCLAIMER.md             report disclaimer and verified scope
docs/STATISTICAL_REVIEW.md     independent statistical review brief (<= 10,000 chars, synthetic only)
docs/PERFORMANCE_BUDGET.md     measured runtimes, memory budgets, unmeasured items
docs/GOLDEN_TESTS.md           golden regression fixtures for each analysis
docs/FUZZ_TESTING.md           malformed-input and mutation tests
docs/OFFLINE_CHECK.md          network-blocked demo verification
docs/templates/                contract/delivery templates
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
