# OmicsFlow modality modules

Single repo, independent modality modules. Each module owns its own directory, dependencies,
public datasets, tests, gate and report. The core `omicsflow` CLI only wires modules through
the adapter protocol below; heavy dependencies stay inside each module's environment.

## Module layout (required)

```
modules/<modality>/
  README.md                 what it does, inputs, outputs, public validation, limits
  PROGRESS.md               current status, blockers, cross-group requests
  pyproject.toml            or requirements.lock (pinned)
  <package>/                importable code + CLI
  data/public/PROVENANCE.json
  tests/test_*.py
  docs/                     methods, data sources, limitations
```

## Adapter protocol

Command:
`python -m <package> run --input <input_dir> --out <out_dir> [--name <dataset>]`

Must write under `<out_dir>`:
- `report.html` — self-contained (images base64 embedded)
- `summary.json`, `qc.json`, `run_manifest.json`, `delivery.json`
- `figures/figures_manifest.json` + PNG (300 dpi) + PDF
- `tables/*.tsv`
- `module_card.json` — UI card metadata (id, title, summary, inputs, outputs, gate_status, preview_image)

And `python -m <package> gate --out <out_dir>` (or `scripts/gate_<modality>.py`) writes
`validation_report.json` + `validation_report.md`, exit 0 only if all checks pass.

`figures_manifest.json` item schema:
`id, file_png, file_pdf, title, caption_zh, how_to_read_zh, n, test`

Rules:
- Missing manifest/figure => report shows "图表模块开发中"; never an empty 8 KB shell report.
- Report must include auto-generated "数据与分析流程" section from run_manifest/provenance:
  (1) data source (dataset, accession/URL, n samples, n features, groups),
  (2) input files (name, format, size),
  (3) one-line workflow with tool+version and output dir,
  (4) verified items with actual numbers. Missing field => omit; never fabricate.
- Use public data only. Store raw downloads in `.cache/datasets/<modality>/` (gitignored);
  standardized small fixtures in `modules/<modality>/data/public/`.
- Own only your module directory; cross-group needs go in `PROGRESS.md`.
