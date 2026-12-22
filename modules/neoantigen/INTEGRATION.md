# OmicsFlow integration notes (neoantigen module)

- Source: standalone NeoAgFlow v0.1.0 (validated 2026-12-17 on a cloud VM).
- Public gate baseline (unchanged thresholds): Neoantimon 114/114 peptide matching, pVACtools novel
  420/420 = 100% recall, reproducibility 12/12, 7 figures, report embeds 7/7.
- Module contract (this repo, `modules/README.md`):
  - adapter: `python -m neoagflow run --input <dir> --out <dir> [--name <dataset>]`
  - gate: `python -m neoagflow gate --public-dir data/public --out <dir>` (exit 0 only when PASS)
  - output dir: `report.html`, `summary.json`, `qc.json`, `funnel.json`, `run_manifest.json`,
    `delivery.json`, `module_card.json`, `tables/*.tsv`, `figures/figures_manifest.json` + PNG/PDF;
    gate adds `validation_report.json|md`.
- Added in the platform close-out:
  - `neoagflow/deliver.py` — `tables/` sync, `delivery.json` (role + bytes + sha256),
    `module_card.json` (id/title/summary/inputs/outputs/gate_status/preview_image/data_sources/limits),
    `update_gate_status()` after gate runs.
  - `gate` subcommand (alias of `validate-public`) + per-dataset `validation_report.json|md`.
  - `THIRD_PARTY.md`, `PROGRESS.md`, `docs/PVACTOOLS_SMOKE.md`, `scripts/pvactools_smoke.py` (optional backend).
  - tests for adapter input resolution and the delivery contract in `tests/test_neoagflow.py`.
- Not done / limits: pVACtools backend is optional and `NOT_EVALUATED` when not installed;
  MHCflurry model weights are not committed (fetched separately, see README).
