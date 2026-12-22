"""Self-contained HTML report builder for NeoAgFlow."""
from __future__ import annotations

import base64
from pathlib import Path
from typing import Any

import pandas as pd
from jinja2 import Environment, FileSystemLoader, select_autoescape

TEMPLATE_DIR = Path(__file__).parent / "templates"


def _b64(path: Path) -> str:
    return base64.b64encode(path.read_bytes()).decode("ascii")


def write_report(out_dir: str | Path, summary: dict[str, Any], qc: dict[str, Any],
                 provenance: dict[str, Any], fig_manifest: list[dict]) -> Path:
    out = Path(out_dir)
    figs = []
    for f in fig_manifest:
        p = out / "figures" / f["file_png"]
        figs.append({**f, "data_uri": f"data:image/png;base64,{_b64(p)}" if p.exists() else ""})
    top_path = out / "top_candidates.tsv"
    top = pd.read_csv(top_path, sep="\t").head(15) if top_path.exists() else pd.DataFrame()
    top_rows = []
    if not top.empty:
        cols = ["rank", "gene", "peptide", "hla", "length", "variant_type", "vaf", "expression_tpm",
                "affinity_nM", "affinity_percentile", "presentation_percentile", "binding_class", "score"]
        for _, r in top.iterrows():
            row = {}
            for c in cols:
                v = r.get(c, "")
                if c in ("vaf", "expression_tpm", "affinity_nM", "affinity_percentile",
                         "presentation_percentile", "score") and pd.notna(v):
                    row[c] = f"{float(v):.4g}" if c != "affinity_nM" else f"{float(v):.1f}"
                else:
                    row[c] = "" if pd.isna(v) else str(v)
            top_rows.append(row)
    env = Environment(loader=FileSystemLoader(str(TEMPLATE_DIR)), autoescape=select_autoescape(["html", "j2"]))
    # Jinja needs .j2 loader path match; load template by filename
    tpl = env.get_template("report.html.j2")
    html = tpl.render(summary=summary, qc=qc, provenance=provenance, figures=figs,
                      top_rows=top_rows,
                      funnel=summary.get("funnel", {}),
                      n_figures=len(figs))
    (out / "report.html").write_text(html, encoding="utf-8")
    return out / "report.html"