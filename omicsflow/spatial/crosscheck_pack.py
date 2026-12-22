"""Crosscheck numeric claim pack for spatial deliveries (crosscheck/0.1 compatible)."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd


def _fmt(v) -> str:
    if isinstance(v, float):
        return f"{v:.6g}"
    return str(v)


def write_spatial_crosscheck(out: Path, summary: dict, qc: dict, markers: pd.DataFrame,
                             svg: pd.DataFrame, domains: pd.DataFrame, params: dict) -> None:
    pack = out / "98.SupFile" / "crosscheck_pack"
    (pack / "data").mkdir(parents=True, exist_ok=True)
    metrics: list[tuple[str, float | int]] = [
        ("n_spots_raw", int(qc["n_spots_raw"])),
        ("n_spots_filtered", int(qc["n_spots_filtered"])),
        ("n_genes_raw", int(qc["n_genes_raw"])),
        ("n_genes_filtered", int(qc["n_genes_filtered"])),
        ("n_spatial_domains", int(summary["n_spatial_domains"])),
        ("n_expression_clusters", int(summary["n_expression_clusters"])),
        ("n_svg_tested", int(len(svg))),
        ("n_svg_significant", int((pd.to_numeric(svg["padj"], errors="coerce") < 0.05).sum()) if len(svg) else 0),
        ("n_marker_rows", int(len(markers))),
        ("n_marker_top20", int((pd.to_numeric(markers.get("rank", pd.Series(dtype=float)), errors="coerce") <= 20).sum()) if len(markers) else 0),
        ("n_domains_table_rows", int(len(domains))),
        ("n_labels", int(summary.get("metrics", {}).get("n_labels", 0))),
        ("n_labeled_spots", int(summary.get("metrics", {}).get("n_labeled_spots", 0))),
        ("n_canonical_present", int(sum(1 for v in summary.get("canonical_markers", {}).values() if v.get("present")))),
    ]
    # numeric metrics (avoid NaN)
    if "ari_spatial_vs_labels" in summary.get("metrics", {}):
        metrics.append(("ari_spatial_vs_labels_x100", round(float(summary["metrics"]["ari_spatial_vs_labels"]) * 100, 4)))
    metrics.append(("n_figures", int(summary.get("figures_count", 0))))
    df = pd.DataFrame(metrics, columns=["metric", "value"])
    df.to_csv(pack / "data" / "summary.csv", index=False)

    lines = [
        "# spatial · 数值核对包（crosscheck/0.1）",
        "",
        "本包由 OmicsFlow spatial 引擎从交付表与 summary/qc 自动生成，覆盖样本、基因、空间域、SVG、marker 与评估指标。",
    ]
    claims = []
    for i, (metric, value) in enumerate(metrics, 1):
        text = f"{metric} = {_fmt(value)}"
        lines.append(text)
        line_no = len(lines)
        cid1 = f"C{len(claims)+1:03d}"
        claims.append({
            "id": cid1, "kind": "csv_cell", "type": "numeric", "text": text,
            "locator": f"report.md#L{line_no}",
            "params": {"file": "data/summary.csv", "where": {"metric": metric}, "column": "value",
                       "expected": float(value) if isinstance(value, float) else int(value), "tol": 1e-4},
            "comparison": None, "unit": "", "asserts_direction": None, "statistic": "value", "design": "observational",
        })
        cid2 = f"C{len(claims)+1:03d}"
        claims.append({
            "id": cid2, "kind": "text_number", "type": "numeric", "text": text,
            "locator": f"report.md#L{line_no}",
            "params": {"file": "report.md", "quote": text, "value": float(value) if isinstance(value, float) else int(value), "tol": 1e-4},
            "comparison": None, "unit": "", "asserts_direction": None, "statistic": "value", "design": "observational",
        })
    (pack / "report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (pack / "claims.json").write_text(json.dumps({
        "schema": "crosscheck.claims/0.1", "claims": claims,
    }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    def sha(p: Path) -> str:
        return hashlib.sha256(p.read_bytes()).hexdigest()
    manifest = {
        "schema": "crosscheck.manifest/0.1",
        "files": {
            "report.md": sha(pack / "report.md"),
            "data/summary.csv": sha(pack / "data" / "summary.csv"),
        },
    }
    (pack / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")