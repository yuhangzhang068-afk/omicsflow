# OmicsFlow

One-command bulk RNA-seq analysis that produces a **delivery-ready result package**: QC, alignment,
quantification, differential expression, enrichment, plots, a report, and a reproducibility record —
with a predictable folder layout that a sequencing-service customer can hand straight to a
collaborator.

> **Project status: early.** This repository currently contains the M0 tidy-up of a Day 1 spike plus
> a survey of which mature components to borrow. **There is no product code yet.** The only thing
> that has actually been run end-to-end is the upstream pipeline `nf-core/rnaseq` 3.28.0 on its
> official `test` profile. Everything below is labelled 实测 / 仅设计 / 未验证 accordingly.

中文说明见 [README.zh-CN.md](README.zh-CN.md)。

## What has actually been verified

| Item | Status | Evidence |
|---|---|---|
| `nf-core/rnaseq` 3.28.0 runs on Apple Silicon with native arm64 images | **实测** | 3 successful runs; 26 arm64 + 3 amd64 images; see [docs/BENCHMARK_DAY1.md](docs/BENCHMARK_DAY1.md) |
| Fastest end-to-end upstream run with images and data already local | **实测** | 4m50s wall clock, 234 tasks, 0 failed |
| Output size of one complete upstream run on the test data | **实测** | 69 MB `pipeline_out` |
| Container image footprint of the full rnaseq set | **实测** | 29 images, 28.35 GB on disk inside a 40 GiB VM |
| `work/` directory size of a run | **未实测** | all Day 1 `work/` directories were deleted |
| Cold pull (all images from scratch) to a successful run | **未实测** | no Day 1 run was both cold and successful |
| "20 minutes" and "10 GB per run" claims | **未验证** | no measurement supports them yet |
| Differential expression, enrichment, delivery package, report, CLI | **仅设计** | planned; downstream approach surveyed in [docs/research/DOWNSTREAM_SURVEY.md](docs/research/DOWNSTREAM_SURVEY.md) |
| Continuous integration | **未验证** | no CI has been run |

## Relationship with nf-core

OmicsFlow does not reimplement RNA-seq analysis. Upstream work is delegated to
[nf-core/rnaseq](https://github.com/nf-core/rnaseq) (MIT) and the downstream half to mature,
actively maintained components; our own code is limited to orchestration, a standardised delivery
layout, a Chinese report layer, reproducibility records and a one-command interface.

We are grateful to the nf-core community. `nf-core/rnaseq` and the `nf-core/test-datasets` data are
MIT licensed; test data provenance and checksums are recorded in
[docs/DATASETS.md](docs/DATASETS.md) and `omicsflow/datasets/registry.json`.

## Repository layout (current)

```
workflows/run_nfcore.sh              run one nf-core pipeline with disk guard + observability
workflows/config/                    resource caps and trace settings for an 8 GiB container VM
omicsflow/datasets/fetch_testdata.py download + checksum the official test data (pinned commits)
omicsflow/datasets/registry.json     generated provenance record (source, mirror, sha256, bytes)
scripts/nf                           wrapper for the pinned Nextflow
scripts/summarise_run.py             summarise one run directory
docs/BENCHMARK_DAY1.md               measured Day 1 numbers, including what could not be measured
docs/DATASETS.md                     test data: source, licence, checksums
docs/ROADMAP.md                      scope, later lines, and what will not run on this machine
docs/research/DOWNSTREAM_SURVEY.md   what to borrow, what to add, what we write ourselves
```

## Environment this was measured on

Apple M5 (arm64), 16 GB RAM, macOS 27.2.1, colima profile `omicsflow` (8 CPUs, 8 GiB RAM, 40 GiB
disk, vz + Rosetta), Docker 29.10.1 client / 29.5.2 server, Java 26.0.1, Nextflow 26.04.9, R 4.6.1.
The container VM is small, so `workflows/config/laptop_resources.config` caps nf-core's memory
tiers at 6 GB; without it the pipeline dies in `BBMAP_BBSPLIT`, which asks for a 12 GB Java heap.

## Running the Day 1 pieces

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

## Known limits of the demo data

The official `nf-core/rnaseq` test profile uses a 234 KB *Saccharomyces cerevisiae* chromosome I
reference with **124 annotated genes** and 5 samples (n=2 / n=2 / n=1). It proves the pipeline runs;
it is not enough to demonstrate differential expression or gene-set enrichment. A separate public
dataset for the downstream showcase is being selected — see the survey.

## Licence

MIT, © 2026 Zhang Yuhang (张宇航). See [LICENSE](LICENSE).
