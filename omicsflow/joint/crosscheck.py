"""Crosscheck claims pack for the joint delivery (>=24 claims, schema crosscheck.claims/0.1).

Every numeric claim is computed from the same values written to ``data/*.csv`` and is paired
with a ``text_number`` claim pointing at the exact sentence in ``report.md``; data files also
carry ``file_hash`` claims. The pack is verified with agent-crosscheck when available.
"""

from __future__ import annotations

import hashlib
import shutil
from pathlib import Path

import pandas as pd

from .contrast import diff_column, label
from .common import fmt, write_json

PACK_SCHEMA = "crosscheck.claims/0.1"
PACK_MANIFEST = "crosscheck.manifest/0.1"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class PackBook:
    """Minimal deterministic sentence/claim writer (same structure as the scrna pack)."""

    def __init__(self, title: str, intro: str):
        self.lines = [f"# {title}", "", intro]
        self.claims: list[dict] = []
        self.data_files: list[str] = []

    def add_data_file(self, relative: str) -> None:
        if relative not in self.data_files:
            self.data_files.append(relative)

    def line(self, text: str) -> int:
        self.lines.append(text)
        return len(self.lines)

    def _claim(self, kind: str, ctype: str, text: str, line: int, params: dict, *,
               direction=None, unit="", comparison=None, statistic="value",
               design="observational"):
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
                       metric_key: str, unit: str = "", direction=None,
                       statistic: str = "value"):
        self.add_data_file(file)
        line = self.line(sentence)
        if numeric:
            expected = int(round(float(shown))) if decimals <= 0 else float(shown)
            value = expected
        else:
            expected = shown
            value = shown
        data_text = f"{metric_key} = {shown}"
        self._claim("csv_cell", "numeric" if numeric else "text", data_text, line,
                    {"file": file, "where": where, "column": column,
                     "expected": expected, "tol": 0},
                    direction=direction, unit=unit, comparison=None,
                    statistic=statistic, design="observational")
        self._claim("text_number", "numeric", sentence, line,
                    {"file": "report.md", "quote": quote, "value": value, "tol": 0},
                    direction=direction, unit=unit, comparison=None,
                    statistic=statistic, design="observational")

    def file_hashes(self, pack: Path) -> None:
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
                   {"schema": PACK_MANIFEST,
                    "files": {f: _sha256(pack / f) for f in files}})
        return {"claims": len(self.claims), "sentences": len(self.lines) - 3,
                "files": files}


def build_claims_pack(pack_dir: Path, ctx: dict) -> dict:
    """Write the claims pack from the loaded package tables; returns pack summary."""
    pack_dir = Path(pack_dir)
    if pack_dir.exists():
        shutil.rmtree(pack_dir)
    data_dir = pack_dir / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    tables = ctx["tables"]
    deconv = ctx["summaries"]["deconv"]
    kt = ctx["summaries"]["known_truth"]
    bm = ctx["summaries"]["bulk_mapping"]
    ps = ctx["summaries"]["pseudobulk"]

    book = PackBook(
        "OmicsFlow joint 数值核对包 / numeric crosscheck pack",
        "本文件每行一句含数字的陈述；所有数字取自同一运行写出的数据表（02-05 与 summary）。")

    # ---- summary_metrics.csv ----
    kt_metrics = kt["methods"]
    reg = tables["beta_regression"]
    slope = reg[(reg["method"] == "music") & (reg["term_key"] == "hba1c")].iloc[0]
    r2_music = float(reg[reg["method"] == "music"]["r_squared"].iloc[0])
    gd = deconv.get("group_differences", {})
    summary_rows = [
        ("reference_genes", str(int(deconv["reference"]["genes"])), "参考基因组唯一基因数为 {} 个。", "基因数为 {} 个", "个", 0),
        ("reference_cells", str(int(deconv["reference"]["cells"])), "健康单细胞参考细胞数为 {} 个。", "参考细胞数为 {} 个", "个", 0),
        ("bulk_features", str(int(deconv["bulk"]["features"])), "bulk 数据特征数为 {} 个。", "特征数为 {} 个", "个", 0),
        ("bulk_samples", str(int(deconv["bulk"]["samples"])), "bulk 数据样本数为 {} 个。", "样本数为 {} 个", "个", 0),
        ("n_normal", str(int(deconv["group_differences"]["n_normal"])), "回归/组间检验中 Normal 样本数为 {} 个。", "Normal 样本数为 {} 个", "个", 0),
        ("n_t2d", str(int(deconv["group_differences"]["n_t2d"])), "回归/组间检验中 T2D 样本数为 {} 个。", "T2D 样本数为 {} 个", "个", 0),
        ("n_missing_hba1c", str(int(deconv["group_differences"]["n_missing_hba1c"])), "HbA1c 缺失样本数为 {} 个。", "缺失样本数为 {} 个", "个", 0),
        ("known_truth_n_pseudo_bulks", str(int(tables["known_truth_proportions"]["pseudo_bulk"].nunique())),
         "Known-truth 合成 pseudo-bulk 数为 {} 个。", "pseudo-bulk 数为 {} 个", "个", 0),
        ("music_known_truth_rmsd", fmt(kt_metrics["music"]["rmsd"], 6),
         "MuSiC 主方法 known-truth 整体 RMSD 为 {}。", "整体 RMSD 为 {}", "", 6),
        ("music_known_truth_pearson", fmt(kt_metrics["music"]["pearson_r"], 6),
         "MuSiC 主方法 known-truth 整体 Pearson r 为 {}。", "整体 Pearson r 为 {}", "", 6),
        ("music_nnls_known_truth_rmsd", fmt(kt_metrics["music_nnls"]["rmsd"], 6),
         "MuSiC NNLS 基线 known-truth 整体 RMSD 为 {}。", "整体 RMSD 为 {}", "", 6),
        ("bisque_known_truth_rmsd", fmt(kt_metrics["bisque"]["rmsd"], 6),
         "BisqueRNA 副方法 known-truth 整体 RMSD 为 {}。", "整体 RMSD 为 {}", "", 6),
        ("bisque_known_truth_pearson", fmt(kt_metrics["bisque"]["pearson_r"], 6),
         "BisqueRNA 副方法 known-truth 整体 Pearson r 为 {}。", "整体 Pearson r 为 {}", "", 6),
        ("music_tutorial_hba1c_slope", fmt(slope["estimate"], 6),
         "MuSiC 教程回归中 beta 对 HbA1c 的斜率为 {}。", "斜率为 {}", "", 6),
        ("music_tutorial_r_squared", fmt(r2_music, 6),
         "MuSiC 教程回归的 R² 为 {}。", "R² 为 {}", "", 6),
        ("method_agreement_median_type_pearson", fmt(deconv["method_agreement"]["median_type_pearson_r"], 6),
         "MuSiC 与 BisqueRNA 逐细胞类型 Pearson r 的中位数为 {}。", "中位数为 {}", "", 6),
        ("method_agreement_overall_pearson", fmt(deconv["method_agreement"]["overall_pearson_r"], 6),
         "MuSiC 与 BisqueRNA 整体 534 对比例的 Pearson r 为 {}。", "Pearson r 为 {}", "", 6),
        ("bulk_de_genes_tested", str(int(bm["bulk_de"]["genes_tested"])),
         "bulk limma-voom 检验基因数为 {} 个。", "基因数为 {} 个", "个", 0),
        ("bulk_de_significant_bh_0_05", str(int(bm["bulk_de"]["significant_bh_0.05"])),
         "bulk limma-voom BH adj.P.Val<0.05 显著基因数为 {} 个。", "显著基因数为 {} 个", "个", 0),
        ("bulk_de_up", str(int(bm["bulk_de"]["up"])),
         "bulk limma-voom 显著上调基因数为 {} 个。", "上调基因数为 {} 个", "个", 0),
        ("bulk_de_down", str(int(bm["bulk_de"]["down"])),
         "bulk limma-voom 显著下调基因数为 {} 个。", "下调基因数为 {} 个", "个", 0),
        ("marker_genes_total", str(int(sum(bm["markers"]["per_cell_type"].values()))),
         "6 类细胞类型 marker 总数为 {} 个。", "总数为 {} 个", "个", 0),
        ("decoupler_beta_score", fmt(bm["decoupler"]["scores"]["beta"], 6),
         "decoupleR ULM 对 beta marker 的活性得分为 {}。", "活性得分为 {}", "", 6),
        ("muscat_genes_tested_total", str(int(sum(v["n_genes_tested"] for v in ps["per_cell_type"].values()))),
         "muscat 逐类检验基因数合计为 {} 个。", "合计为 {} 个", "个", 0),
        ("muscat_significant_total", str(int(sum(v["n_significant"] for v in ps["per_cell_type"].values()))),
         "muscat 在 p_adj.loc<0.05 下显著基因合计为 {} 个。", "显著基因合计为 {} 个", "个", 0),
    ]
    summary_df = pd.DataFrame([{"metric": m, "value": v} for m, v, _, _, _, _ in summary_rows])
    summary_df.to_csv(data_dir / "summary_metrics.csv", index=False)
    for metric, shown, sentence_t, quote_t, unit, decimals in summary_rows:
        sentence = sentence_t.format(shown)
        book.sentence_claim(sentence, file="data/summary_metrics.csv",
                            where={"metric": metric}, column="value", shown=shown,
                            numeric=True, decimals=decimals,
                            quote=quote_t.format(shown), metric_key=metric, unit=unit)

    # ---- group_differences.csv (MuSiC rows) ----
    reference = tables.get("reference", "Normal")
    dcol = diff_column(reference)
    gd_m = tables["group_differences"]
    gd_m = gd_m[gd_m["method"] == "music"].copy()
    rows = []
    for _, r in gd_m.iterrows():
        rows.append({
            "method": "music", "cell_type": str(r["cell_type"]),
            "n_normal": str(int(r["n_normal"])), "n_t2d": str(int(r["n_t2d"])),
            "mean_normal": fmt(r["mean_normal"], 6), "mean_t2d": fmt(r["mean_t2d"], 6),
            dcol: fmt(r[dcol], 6),
            "welch_p": fmt(r["welch_p"], 6), "welch_q": fmt(r["welch_q"], 6),
        })
    gd_df = pd.DataFrame(rows)
    gd_df.to_csv(data_dir / "group_differences.csv", index=False)
    for row in rows:
        ct, shown = row["cell_type"], row[dcol]
        sentence = f"MuSiC 中 {ct} 的 {label(reference)} 比例均值差为 {shown}。"
        book.sentence_claim(sentence, file="data/group_differences.csv",
                            where={"method": "music", "cell_type": ct},
                            column=dcol, shown=shown,
                            numeric=True, decimals=6,
                            quote=f"均值差为 {shown}", metric_key=f"music_diff_{ct}")

    # ---- method_agreement.csv ----
    ag = tables["method_agreement"].copy()
    ag_rows = []
    for _, r in ag.iterrows():
        ag_rows.append({
            "cell_type": str(r["cell_type"]), "n": str(int(r["n"])),
            "pearson_r": fmt(r["pearson_r"], 6),
            "mean_abs_diff": fmt(r["mean_abs_diff"], 6),
            "mean_music": fmt(r["mean_music"], 6), "mean_bisque": fmt(r["mean_bisque"], 6),
        })
    ag_df = pd.DataFrame(ag_rows)
    ag_df.to_csv(data_dir / "method_agreement.csv", index=False)
    for row in ag_rows:
        ct, shown = row["cell_type"], row["pearson_r"]
        sentence = f"MuSiC 与 BisqueRNA 在 {ct} 上的比例 Pearson r 为 {shown}。"
        book.sentence_claim(sentence, file="data/method_agreement.csv",
                            where={"cell_type": ct}, column="pearson_r", shown=shown,
                            numeric=True, decimals=6,
                            quote=f"Pearson r 为 {shown}", metric_key=f"pearson_r_{ct}")

    # ---- decoupler_activity.csv ----
    dec = tables["decoupler"].copy()
    dec_rows = []
    for _, r in dec.iterrows():
        score = fmt(r["score"], 6)
        dec_rows.append({
            "source": str(r["source"]), "condition": str(r["condition"]),
            "score": score, "p_value": f"{float(r['p_value']):.6g}",
        })
    dec_df = pd.DataFrame(dec_rows)
    dec_df.to_csv(data_dir / "decoupler_activity.csv", index=False)
    for row in dec_rows:
        src, shown = row["source"], row["score"]
        sentence = f"decoupleR ULM 对 {src} 的活性得分为 {shown}。"
        book.sentence_claim(sentence, file="data/decoupler_activity.csv",
                            where={"source": src, "condition": row["condition"]},
                            column="score", shown=shown, numeric=True, decimals=6,
                            quote=f"活性得分为 {shown}", metric_key=f"decoupler_{src}")

    # ---- known_truth_per_type.csv ----
    km = tables["known_truth_metrics"].copy()
    km = km[km["scope"].str.startswith("cell_type:")].copy()
    km["cell_type"] = km["scope"].str.split(":").str[1]
    kt_rows = []
    for _, r in km.iterrows():
        kt_rows.append({
            "method": str(r["method"]), "cell_type": str(r["cell_type"]),
            "metric": str(r["metric"]), "value": fmt(r["value"], 6),
        })
    kt_df = pd.DataFrame(kt_rows)
    kt_df.to_csv(data_dir / "known_truth_per_type.csv", index=False)
    for row in kt_rows:
        if row["method"] == "music" and row["metric"] == "pearson_r":
            ct, shown = row["cell_type"], row["value"]
            sentence = f"MuSiC 在 {ct} 上的 known-truth Pearson r 为 {shown}。"
            book.sentence_claim(sentence, file="data/known_truth_per_type.csv",
                                where={"method": "music", "cell_type": ct, "metric": "pearson_r"},
                                column="value", shown=shown, numeric=True, decimals=6,
                                quote=f"Pearson r 为 {shown}", metric_key=f"kt_music_pearson_{ct}")

    # ---- muscat_summary.csv ----
    ms_rows = []
    for ct in ["alpha", "beta", "delta", "gamma", "acinar", "ductal"]:
        per = ps["per_cell_type"][ct]
        ms_rows.append({
            "cell_type": ct,
            "n_genes_tested": str(int(per["n_genes_tested"])),
            "n_significant": str(int(per["n_significant"])),
            "up": str(int(per["up"])), "down": str(int(per["down"])),
            "n_samples_retained": str(int(per["n_samples_retained"])),
            "n_normal_samples": str(int(per["n_normal_samples"])),
            "n_t2d_samples": str(int(per["n_t2d_samples"])),
        })
    ms_df = pd.DataFrame(ms_rows)
    ms_df.to_csv(data_dir / "muscat_summary.csv", index=False)
    for row in ms_rows:
        ct, shown = row["cell_type"], row["n_significant"]
        sentence = f"muscat 在 {ct} 中 p_adj.loc<0.05 的显著基因数为 {shown} 个。"
        book.sentence_claim(sentence, file="data/muscat_summary.csv",
                            where={"cell_type": ct}, column="n_significant", shown=shown,
                            numeric=True, decimals=0,
                            quote=f"显著基因数为 {shown} 个", metric_key=f"muscat_sig_{ct}",
                            unit="个")

    summary = book.write(pack_dir)
    summary["data_files"] = [
        "data/summary_metrics.csv", "data/group_differences.csv",
        "data/method_agreement.csv", "data/decoupler_activity.csv",
        "data/known_truth_per_type.csv", "data/muscat_summary.csv",
    ]
    return summary


def verify_pack(pack_dir: Path, sup_dir: Path) -> dict | None:
    """Run agent-crosscheck verify if available; writes verify_report.json + crosscheck_run.json."""
    from omicsflow.crosscheck import find_crosscheck, run as run_crosscheck
    root = find_crosscheck()
    sup_dir = Path(sup_dir)
    if root is None:
        write_json(sup_dir / "crosscheck_run.json",
                   {"ran": False, "reason": "agent-crosscheck not found"})
        return None
    try:
        record = run_crosscheck(pack_dir, root, reproducible=True)
    except Exception as exc:  # noqa: BLE001
        write_json(sup_dir / "crosscheck_run.json",
                   {"ran": False, "reason": f"{type(exc).__name__}: {exc}"})
        return None
    payload = {"ran": True, **record}
    write_json(sup_dir / "crosscheck_run.json", payload)
    return payload
