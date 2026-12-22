"""Crosscheck claims pack for the scrna delivery (≥24 claims, structured fields).

Every claim is computed from the same data frames that are written to ``data/*.csv`` and
``report.md``; a numeric claim is paired with a ``text_number`` claim pointing at the exact
sentence in ``report.md``. If agent-crosscheck is available locally the pack is verified.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from .common import write_json

PACK_SCHEMA = "crosscheck.claims/0.1"
PACK_MANIFEST = "crosscheck.manifest/0.1"


def _sha256(path: Path) -> str:
    import hashlib
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _fmt(value, decimals: int) -> str:
    if decimals <= 0:
        return str(int(round(float(value))))
    return f"{float(value):.{decimals}f}"


class PackBook:
    def __init__(self, title: str, intro: str):
        self.lines = [f"# {title}", "", intro]
        self.claims: list[dict] = []
        self.data_files: list[str] = []

    def add_data_file(self, relative: str):
        if relative not in self.data_files:
            self.data_files.append(relative)

    def line(self, text: str) -> int:
        self.lines.append(text)
        return len(self.lines)

    def _claim(self, kind: str, ctype: str, text: str, line: int, params: dict, *,
               direction=None, unit="", comparison=None, statistic="value",
               design="observational"):
        # crosscheck.claims/0.1 schema (frozen 2026-12-16): comparison is null or
        # {column, numerator, reference}; direction is up/down/flat/null; unit is the
        # literal unit printed after the number ("" when unitless).
        if direction not in ("up", "down", "flat", None):
            direction = None
        if not (isinstance(comparison, dict) and comparison.get("column")):
            comparison = None
        cid = f"C{len(self.claims) + 1:03d}"
        self.claims.append({
            "id": cid, "kind": kind, "type": ctype, "text": text,
            "locator": f"report.md#L{line}", "params": params,
            "comparison": comparison, "unit": unit, "asserts_direction": direction,
            "statistic": statistic, "design": design,
        })
        return cid

    def sentence_claim(self, sentence: str, *, file: str, where: dict, column: str,
                       shown: str, numeric: bool, decimals: int, quote: str,
                       metric_key: str, unit: str = "", direction=None, statistic: str = "value"):
        self.add_data_file(file)
        line = self.line(sentence)
        if numeric:
            expected = int(round(float(shown))) if decimals <= 0 else float(shown)
            value = expected
        else:
            expected = shown
            value = shown
        tol = 0
        data_text = f"{metric_key} = {shown}"
        self._claim("csv_cell", "numeric" if numeric else "text", data_text, line,
                    {"file": file, "where": where, "column": column, "expected": expected, "tol": tol},
                    direction=direction, unit=unit, comparison=None,
                    statistic=statistic, design="observational")
        self._claim("text_number", "numeric", sentence, line,
                    {"file": "report.md", "quote": quote, "value": value, "tol": 0},
                    direction=direction, unit=unit, comparison=None,
                    statistic=statistic, design="observational")

    def file_hashes(self, pack: Path):
        for relative in self.data_files:
            self._claim("file_hash", "hash", f"{relative} 的 sha256 与清单一致", 3,
                        {"file": relative, "sha256": _sha256(pack / relative)},
                        direction=None, unit="", comparison=None, statistic="hash")

    def write(self, pack: Path) -> dict:
        pack.mkdir(parents=True, exist_ok=True)
        self.file_hashes(pack)
        (pack / "report.md").write_text("\n".join(self.lines) + "\n", encoding="utf-8")
        write_json(pack / "claims.json", {"schema": PACK_SCHEMA, "claims": self.claims})
        files = ["report.md"] + list(self.data_files)
        write_json(pack / "manifest.json",
                   {"schema": PACK_MANIFEST, "files": {f: _sha256(pack / f) for f in files}})
        return {"claims": len(self.claims), "sentences": len(self.lines) - 3, "files": files}


def build_claims_pack(pack_dir: Path, ctx: dict) -> dict:
    """Write the crosscheck pack from the run context; returns pack summary."""
    pack_dir = Path(pack_dir)
    data_dir = pack_dir / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    qc = ctx["qc"]
    info_pre = ctx["preprocess"]
    info_ann = ctx["annotation_info"]
    de_tables = ctx["de_tables"]
    de_info = ctx["de_info"]
    comp_tables = ctx["comp_tables"]
    cluster_counts = ctx["cluster_counts"]
    markers = ctx["markers"]
    cluster_ann = ctx["annotation_tables"]["cluster_annotation"]

    book = PackBook("OmicsFlow scrna 数值核对包 / numeric crosscheck pack",
                    "本文件每行一句含数字的陈述；所有数字取自同一运行写出的数据表。")

    # ---- summary_metrics.csv ----
    metrics = [
        ("n_cells_raw", str(int(qc["n_cells_raw"]))),
        ("n_cells_after_qc_filter", str(int(qc["n_cells_after_qc_filter"]))),
        ("n_cells_filtered", str(int(qc["n_cells_filtered"]))),
        ("n_genes_raw", str(int(qc["n_genes_raw"]))),
        ("n_genes_filtered", str(int(qc["n_genes_filtered"]))),
        ("doublet_count", str(int(qc["doublet_count"]))),
        ("doublet_rate", _fmt(qc["doublet_rate"], 4)),
        ("n_clusters", str(int(info_pre["clustering"]["n_clusters"]))),
        ("n_hvg", str(int(info_pre["hvg"]["n_hvg"]))),
        ("n_cells_assigned", str(int(info_ann["n_assigned"]))),
        ("n_cells_unannotated", str(int(info_ann["n_unannotated"]))),
        ("assigned_fraction", _fmt(info_ann["assigned_fraction"], 4)),
    ]
    if de_info.get("tested"):
        metrics += [("n_de_tested_cell_types", str(int(de_info.get("tested_cell_types", 0)))),
                    ("n_de_significant_total", str(int(de_info.get("n_significant_total", 0))))]
    integ = info_pre["integration"]
    if integ.get("performed"):
        metrics += [("batch_mixing_before", _fmt(integ["before"]["batch_mixing_score"], 4)),
                    ("batch_mixing_after", _fmt(integ["after"]["batch_mixing_score"], 4))]
    metrics_df = pd.DataFrame(metrics, columns=["metric", "value"])
    metrics_df.to_csv(data_dir / "summary_metrics.csv", index=False)

    sentences = {
        "n_cells_raw": ("原始输入细胞数为 {} 个。", "原始输入细胞数为 {}"),
        "n_cells_after_qc_filter": ("MAD 质控后细胞数为 {} 个。", "质控后细胞数为 {}"),
        "n_cells_filtered": ("去除双细胞后最终细胞数为 {} 个。", "最终细胞数为 {}"),
        "n_genes_raw": ("原始基因数为 {} 个。", "原始基因数为 {}"),
        "n_genes_filtered": ("过滤后基因数为 {} 个。", "过滤后基因数为 {}"),
        "doublet_count": ("预测双细胞数为 {} 个。", "预测双细胞数为 {}"),
        "doublet_rate": ("双细胞比例为 {}。", "双细胞比例为 {}"),
        "n_clusters": ("Leiden 聚类簇数为 {} 个。", "聚类簇数为 {}"),
        "n_hvg": ("高变基因数为 {} 个。", "高变基因数为 {}"),
        "n_cells_assigned": ("注释到某种细胞类型的细胞数为 {} 个。", "注释到某种细胞类型的细胞数为 {}"),
        "n_cells_unannotated": ("未注释细胞数为 {} 个。", "未注释细胞数为 {}"),
        "assigned_fraction": ("细胞注释赋值比例为 {}。", "注释赋值比例为 {}"),
        "n_de_tested_cell_types": ("接受伪批量差异检验的细胞类型数为 {} 个。", "细胞类型数为 {} 个"),
        "n_de_significant_total": ("伪批量差异检验显著基因总数为 {} 个。", "显著基因总数为 {}"),
        "batch_mixing_before": ("Harmony 整合前批次混合度为 {}。", "整合前批次混合度为 {}"),
        "batch_mixing_after": ("Harmony 整合后批次混合度为 {}。", "整合后批次混合度为 {}"),
    }
    for metric, shown in metrics:
        decimals = 0 if "." not in shown else len(shown.split(".")[1])
        numeric = True
        sentence_t, quote_t = sentences[metric]
        book.sentence_claim(sentence_t.format(shown), file="data/summary_metrics.csv",
                            where={"metric": metric}, column="value", shown=shown,
                            numeric=numeric, decimals=decimals,
                            quote=quote_t.format(shown), metric_key=metric,
                            unit="个" if decimals == 0 else "")

    # ---- cluster_counts.csv ----
    cc = cluster_counts.copy()
    cc["cluster"] = cc["cluster"].astype(str)
    cc["n_cells"] = cc["n_cells"].astype(int)
    cc = cc.sort_values("cluster", key=lambda s: s.astype(str).str.extract(r"(\d+)")[0].astype(float))
    cc.to_csv(data_dir / "cluster_counts.csv", index=False)
    for _, row in cc.head(20).iterrows():
        cl, n = str(row["cluster"]), int(row["n_cells"])
        sentence = f"簇 {cl} 的细胞数为 {n} 个。"
        book.sentence_claim(sentence, file="data/cluster_counts.csv", where={"cluster": cl},
                            column="n_cells", shown=str(n), numeric=True, decimals=0,
                            quote=f"细胞数为 {n} 个", metric_key=f"n_cells_cluster_{cl}",
                            unit="个")

    # ---- markers_top.csv ----
    mk = markers.copy()
    mk["cluster"] = mk["cluster"].astype(str)
    mk["rank"] = mk["rank"].astype(int)
    topm = mk[mk["rank"] <= 5].copy()
    topm["score_shown"] = topm["score"].map(lambda v: _fmt(v, 4))
    topm_out = pd.DataFrame({
        "cluster": topm["cluster"], "rank": topm["rank"].astype(str), "gene": topm["gene"].astype(str),
        "score": topm["score_shown"],
        "logfoldchange": topm["logfoldchange"].map(lambda v: _fmt(v, 4)),
        "padj": topm["padj"].map(lambda v: f"{float(v):.4g}"),
    })
    topm_out.to_csv(data_dir / "markers_top.csv", index=False)
    for _, row in topm_out[topm_out["rank"] == "1"].iterrows():
        cl, gene, shown = str(row["cluster"]), str(row["gene"]), str(row["score"])
        sentence = f"簇 {cl} 排名第一的标志基因为 {gene}，Wilcoxon 得分为 {shown}。"
        book.sentence_claim(sentence, file="data/markers_top.csv",
                            where={"cluster": cl, "rank": "1"}, column="score", shown=shown,
                            numeric=True, decimals=4, quote=f"Wilcoxon 得分为 {shown}",
                            metric_key=f"top_marker_score_cluster_{cl}", unit="")

    # ---- annotation_clusters.csv ----
    ann = cluster_ann.copy()
    ann["cluster"] = ann["cluster"].astype(str)
    ann["confidence_shown"] = ann["confidence"].map(lambda v: _fmt(v, 4))
    ann_out = pd.DataFrame({
        "cluster": ann["cluster"], "cell_type": ann["cell_type"].astype(str),
        "confidence": ann["confidence_shown"],
        "reference_label": ann["reference_label"].astype(str),
    })
    ann_out.to_csv(data_dir / "annotation_clusters.csv", index=False)
    for _, row in ann_out.iterrows():
        cl, shown = str(row["cluster"]), str(row["confidence"])
        sentence = f"簇 {cl} 的注释置信度为 {shown}。"
        book.sentence_claim(sentence, file="data/annotation_clusters.csv", where={"cluster": cl},
                            column="confidence", shown=shown, numeric=True, decimals=4,
                            quote=f"注释置信度为 {shown}", metric_key=f"confidence_cluster_{cl}",
                            unit="")

    # ---- de_summary.csv ----
    de_sum = de_tables.get("pseudobulk_summary", pd.DataFrame())
    if de_sum is not None and len(de_sum):
        de_test = de_sum[de_sum["tested"].astype(bool)].copy()
    else:
        de_test = pd.DataFrame()
    de_cols = ["cell_type", "contrast", "n_samples_ref", "n_samples_target", "n_significant", "n_up", "n_down"]
    if len(de_test):
        de_out = de_test[de_cols].copy()
        for c in ("n_samples_ref", "n_samples_target", "n_significant", "n_up", "n_down"):
            de_out[c] = de_out[c].astype(int).astype(str)
        de_out.to_csv(data_dir / "de_summary.csv", index=False)
        for _, row in de_out.iterrows():
            ct, contrast = str(row["cell_type"]), str(row["contrast"])
            for col, label in (("n_up", "显著上调基因数"), ("n_down", "显著下调基因数")):
                n = int(row[col])
                sentence = f"细胞类型 {ct} 在对比 {contrast} 中的{label}为 {n} 个。"
                book.sentence_claim(sentence, file="data/de_summary.csv",
                                    where={"cell_type": ct, "contrast": contrast},
                                    column=col, shown=str(n), numeric=True, decimals=0,
                                    quote=f"{label}为 {n} 个",
                                    metric_key=f"{col}_{ct}_{contrast}", unit="个")
    else:
        pd.DataFrame(columns=de_cols).to_csv(data_dir / "de_summary.csv", index=False)

    # ---- composition_group.csv ----
    comp = comp_tables.get("composition", pd.DataFrame())
    if comp is not None and len(comp):
        grp_mean = (comp.groupby(["cell_type", "group"], observed=True)["proportion"]
                    .agg(["mean", "count"]).reset_index()
                    .rename(columns={"mean": "mean_proportion", "count": "n_samples"}))
        grp_mean["mean_shown"] = grp_mean["mean_proportion"].map(lambda v: _fmt(v, 4))
        comp_out = pd.DataFrame({
            "cell_type": grp_mean["cell_type"].astype(str), "group": grp_mean["group"].astype(str),
            "mean_proportion": grp_mean["mean_shown"], "n_samples": grp_mean["n_samples"].astype(int).astype(str),
        })
        comp_out = comp_out.sort_values("mean_proportion", ascending=False, key=lambda s: s.astype(float))
        comp_out.to_csv(data_dir / "composition_group.csv", index=False)
        top_comp = comp_out.head(12)
    else:
        comp_out = pd.DataFrame(columns=["cell_type", "group", "mean_proportion", "n_samples"])
        comp_out.to_csv(data_dir / "composition_group.csv", index=False)
        top_comp = comp_out
    for _, row in top_comp.iterrows():
        ct, grp, shown = str(row["cell_type"]), str(row["group"]), str(row["mean_proportion"])
        sentence = f"分组 {grp} 中细胞类型 {ct} 的平均比例为 {shown}。"
        book.sentence_claim(sentence, file="data/composition_group.csv",
                            where={"cell_type": ct, "group": grp}, column="mean_proportion",
                            shown=shown, numeric=True, decimals=4,
                            quote=f"类型 {ct} 的平均比例为 {shown}",
                            metric_key=f"mean_proportion_{ct}_{grp}", unit="")

    summary = book.write(pack_dir)
    summary["data_files"] = ["data/summary_metrics.csv", "data/cluster_counts.csv",
                             "data/markers_top.csv", "data/annotation_clusters.csv",
                             "data/de_summary.csv", "data/composition_group.csv"]
    return summary


def verify_pack(pack_dir: Path, sup_dir: Path) -> dict | None:
    """Run agent-crosscheck verify if available; writes verify_report.json in pack_dir."""
    from omicsflow.crosscheck import find_crosscheck, run as run_crosscheck
    root = find_crosscheck()
    if root is None:
        write_json(sup_dir / "crosscheck_run.json", {"ran": False, "reason": "agent-crosscheck not found"})
        return None
    try:
        record = run_crosscheck(pack_dir, root, reproducible=True)
    except Exception as exc:  # noqa: BLE001
        write_json(sup_dir / "crosscheck_run.json", {"ran": False, "reason": f"{type(exc).__name__}: {exc}"})
        return None
    write_json(sup_dir / "crosscheck_run.json", {"ran": True, **record})
    return record