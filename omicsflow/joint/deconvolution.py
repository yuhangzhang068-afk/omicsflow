"""J1 deconvolution statistics: regression, group differences, method agreement, known truth."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

from .common import JointError, read_json, run_r, write_json
from .contrast import diff_column, target_of

CELL_TYPES = ["alpha", "beta", "delta", "gamma", "acinar", "ductal"]

# Published MuSiC tutorial (xuranw.github.io/MuSiC) beta ~ HbA1c + Age + BMI + Gender, n=77.
TUTORIAL = {
    "music": {
        "intercept": 0.877022, "hba1c": -0.061396, "age": 0.002639, "bmi": -0.013620,
        "genderFemale": -0.079874, "hba1c_se": 0.025403, "hba1c_p": 0.0182,
        "r_squared": 0.2439, "adj_r_squared": 0.2019,
    },
    "nnls": {
        "intercept": 0.0950960, "hba1c": -0.0093214, "age": 0.0005268, "bmi": -0.0015116,
        "genderFemale": -0.0037650, "hba1c_se": 0.0072991, "hba1c_p": 0.2057,
        "r_squared": 0.0574, "adj_r_squared": 0.005028,
    },
}
TOLERANCE = {"slope": 0.005, "r_squared": 0.03}
KNOWN_TRUTH_THRESHOLDS = {
    "music": {"rmsd_max": 0.10, "pearson_min": 0.85, "min_types_pearson_0.60": 5, "type_pearson_min": 0.60},
    "bisque": {"rmsd_max": 0.15, "pearson_min": 0.70},
}
AGREEMENT_THRESHOLDS = {"median_type_pearson_min": 0.70, "overall_pearson_min": 0.75}


def _tsv(df: pd.DataFrame, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)
    return path


def load_proportions(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    missing = [c for c in ["sample", *CELL_TYPES] if c not in df.columns]
    if missing:
        raise JointError(f"{path.name}: missing columns {missing}", code="E_JOINT_TABLE")
    df = df[["sample", *CELL_TYPES]].copy()
    for c in CELL_TYPES:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def fit_beta_regression(prop: pd.DataFrame, meta: pd.DataFrame) -> dict:
    df = meta.merge(prop[["sample", "beta"]], on="sample", how="inner")
    df = df.dropna(subset=["hba1c", "age", "bmi", "gender", "beta"]).copy()
    df["genderFemale"] = (df["gender"].astype(str).str.lower() == "female").astype(float)
    X = pd.DataFrame({
        "Intercept": 1.0, "HbA1c": df["hba1c"].astype(float), "Age": df["age"].astype(float),
        "BMI": df["bmi"].astype(float), "GenderFemale": df["genderFemale"],
    })
    y = df["beta"].astype(float).to_numpy()
    fit = sm.OLS(y, X).fit()
    terms = {}
    for name, key in zip(X.columns, ["intercept", "hba1c", "age", "bmi", "genderFemale"]):
        terms[key] = {
            "term": name,
            "estimate": float(fit.params[name]),
            "std_error": float(fit.bse[name]),
            "t_value": float(fit.tvalues[name]),
            "p_value": float(fit.pvalues[name]),
        }
    return {
        "n": int(len(df)),
        "df_resid": int(fit.df_resid),
        "r_squared": float(fit.rsquared),
        "adj_r_squared": float(fit.rsquared_adj),
        "f_statistic": float(fit.fvalue),
        "f_pvalue": float(fit.f_pvalue),
        "residual_se": float(np.sqrt(fit.mse_resid)),
        "terms": terms,
    }


def regression_table(regressions: dict[str, dict]) -> pd.DataFrame:
    rows = []
    for method, res in regressions.items():
        for key, term in res["terms"].items():
            rows.append({
                "method": method, "term_key": key, "term": term["term"],
                "estimate": term["estimate"], "std_error": term["std_error"],
                "t_value": term["t_value"], "p_value": term["p_value"],
                "n": res["n"], "r_squared": res["r_squared"],
                "adj_r_squared": res["adj_r_squared"], "residual_se": res["residual_se"],
                "f_statistic": res["f_statistic"], "f_pvalue": res["f_pvalue"],
            })
    return pd.DataFrame(rows)


def tutorial_comparison(regressions: dict[str, dict]) -> tuple[pd.DataFrame, dict]:
    rows = []
    status = {}
    for method in ("music", "nnls"):
        ours = regressions[method]
        ref = TUTORIAL[method]
        slope = ours["terms"]["hba1c"]["estimate"]
        se = ours["terms"]["hba1c"]["std_error"]
        pval = ours["terms"]["hba1c"]["p_value"]
        slope_diff = slope - ref["hba1c"]
        r2_diff = ours["r_squared"] - ref["r_squared"]
        checks = {
            "same_direction": bool(np.sign(slope) == np.sign(ref["hba1c"])),
            "slope_within_tolerance": bool(abs(slope_diff) <= TOLERANCE["slope"]),
            "r_squared_within_tolerance": bool(abs(r2_diff) <= TOLERANCE["r_squared"]),
        }
        passed = all(checks.values())
        status[method] = {"passed": passed, "checks": checks,
                          "slope_diff": slope_diff, "r_squared_diff": r2_diff}
        rows += [
            {"method": method, "metric": "hba1c_slope", "tutorial": ref["hba1c"], "ours": slope,
             "difference": slope_diff, "threshold": TOLERANCE["slope"], "passed": checks["slope_within_tolerance"]},
            {"method": method, "metric": "hba1c_se", "tutorial": ref["hba1c_se"], "ours": se,
             "difference": se - ref["hba1c_se"], "threshold": None, "passed": None},
            {"method": method, "metric": "hba1c_p", "tutorial": ref["hba1c_p"], "ours": pval,
             "difference": pval - ref["hba1c_p"], "threshold": None, "passed": None},
            {"method": method, "metric": "r_squared", "tutorial": ref["r_squared"], "ours": ours["r_squared"],
             "difference": r2_diff, "threshold": TOLERANCE["r_squared"], "passed": checks["r_squared_within_tolerance"]},
            {"method": method, "metric": "adj_r_squared", "tutorial": ref["adj_r_squared"],
             "ours": ours["adj_r_squared"], "difference": ours["adj_r_squared"] - ref["adj_r_squared"],
             "threshold": None, "passed": None},
            {"method": method, "metric": "intercept", "tutorial": ref["intercept"],
             "ours": ours["terms"]["intercept"]["estimate"],
             "difference": ours["terms"]["intercept"]["estimate"] - ref["intercept"],
             "threshold": None, "passed": None},
            {"method": method, "metric": "genderFemale", "tutorial": ref["genderFemale"],
             "ours": ours["terms"]["genderFemale"]["estimate"],
             "difference": ours["terms"]["genderFemale"]["estimate"] - ref["genderFemale"],
             "threshold": None, "passed": None},
        ]
    df = pd.DataFrame(rows)
    return df, {"tolerance": TOLERANCE, "thresholds": TUTORIAL, "methods": status}


def group_differences(prop: pd.DataFrame, meta: pd.DataFrame, method: str,
                      reference: str = "Normal") -> pd.DataFrame:
    df = meta[["sample", "disease_group"]].merge(prop, on="sample", how="inner")
    normal = df[df["disease_group"] == "Normal"]
    t2d = df[df["disease_group"] == "T2D"]
    rows = []
    for ct in CELL_TYPES:
        n = normal[ct].dropna().to_numpy()
        d = t2d[ct].dropna().to_numpy()
        a, b = (d, n) if reference == "Normal" else (n, d)  # target, reference
        t_stat, p_t = stats.ttest_ind(a, b, equal_var=False)
        u_stat, p_w = stats.mannwhitneyu(a, b, alternative="two-sided")
        rows.append({
            "method": method, "cell_type": ct, "n_normal": int(len(n)), "n_t2d": int(len(d)),
            "mean_normal": float(np.mean(n)), "mean_t2d": float(np.mean(d)),
            diff_column(reference): float(np.mean(a) - np.mean(b)),
            "welch_t": float(t_stat), "welch_p": float(p_t),
            "wilcoxon_u": float(u_stat), "wilcoxon_p": float(p_w),
        })
    out = pd.DataFrame(rows)
    out["welch_q"] = multipletests(out["welch_p"], method="fdr_bh")[1]
    out["wilcoxon_q"] = multipletests(out["wilcoxon_p"], method="fdr_bh")[1]
    return out


def method_agreement(music: pd.DataFrame, bisque: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    m = music.set_index("sample")
    b = bisque.set_index("sample")
    common = [s for s in m.index if s in b.index]
    rows = []
    for ct in CELL_TYPES:
        x = m.loc[common, ct].astype(float)
        y = b.loc[common, ct].astype(float)
        mask = x.notna() & y.notna()
        r = float(np.corrcoef(x[mask], y[mask])[0, 1]) if mask.sum() > 1 else float("nan")
        diff = (x[mask] - y[mask]).abs()
        rows.append({
            "cell_type": ct, "n": int(mask.sum()), "pearson_r": r,
            "mean_abs_diff": float(diff.mean()), "max_abs_diff": float(diff.max()),
            "mean_music": float(x[mask].mean()), "mean_bisque": float(y[mask].mean()),
        })
    per_type = pd.DataFrame(rows)
    x_all = m.loc[common, CELL_TYPES].astype(float).to_numpy().ravel()
    y_all = b.loc[common, CELL_TYPES].astype(float).to_numpy().ravel()
    mask = ~np.isnan(x_all) & ~np.isnan(y_all)
    overall_r = float(np.corrcoef(x_all[mask], y_all[mask])[0, 1])
    median_r = float(per_type["pearson_r"].median())
    checks = {
        "median_type_pearson": median_r >= AGREEMENT_THRESHOLDS["median_type_pearson_min"],
        "overall_pearson": overall_r >= AGREEMENT_THRESHOLDS["overall_pearson_min"],
    }
    summary = {
        "n_samples": len(common),
        "overall_pearson_r": overall_r,
        "median_type_pearson_r": median_r,
        "min_type_pearson_r": float(per_type["pearson_r"].min()),
        "mean_type_pearson_r": float(per_type["pearson_r"].mean()),
        "mean_abs_diff_overall": float(np.mean(np.abs(x_all[mask] - y_all[mask]))),
        "max_row_sum_dev_music": float((m.loc[common, CELL_TYPES].sum(axis=1) - 1).abs().max()),
        "max_row_sum_dev_bisque": float((b.loc[common, CELL_TYPES].sum(axis=1) - 1).abs().max()),
        "thresholds": AGREEMENT_THRESHOLDS,
        "checks": checks,
        "status": "pass" if all(checks.values()) else "deviation",
    }
    return per_type, summary


def known_truth_metrics(long_df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    methods = {"music": "music_proportion", "music_nnls": "music_nnls_proportion",
               "bisque": "bisque_proportion"}
    rows = []
    summary: dict = {"methods": {}, "thresholds": KNOWN_TRUTH_THRESHOLDS}
    for method, col in methods.items():
        sub = long_df.dropna(subset=["true_proportion", col]).copy()
        true = sub["true_proportion"].to_numpy(float)
        pred = sub[col].to_numpy(float)
        err = pred - true
        rmsd = float(np.sqrt(np.mean(err ** 2)))
        mae = float(np.mean(np.abs(err)))
        overall_r = float(np.corrcoef(true, pred)[0, 1])
        row_sums = sub.groupby("pseudo_bulk")[col].sum()
        max_dev = float((row_sums - 1).abs().max())
        per_type_rows = []
        for ct in CELL_TYPES:
            ct_sub = sub[sub["cell_type"] == ct]
            t = ct_sub["true_proportion"].to_numpy(float)
            p = ct_sub[col].to_numpy(float)
            rmse_ct = float(np.sqrt(np.mean((p - t) ** 2)))
            r_ct = float(np.corrcoef(t, p)[0, 1]) if len(t) > 1 else float("nan")
            per_type_rows.append({"cell_type": ct, "n": int(len(ct_sub)), "rmse": rmse_ct,
                                  "mae": float(np.mean(np.abs(p - t))), "pearson_r": r_ct,
                                  "mean_true": float(t.mean()), "mean_pred": float(p.mean())})
            rows.append({"method": method, "scope": f"cell_type:{ct}", "metric": "rmse",
                         "value": rmse_ct, "threshold": None, "passed": None})
            rows.append({"method": method, "scope": f"cell_type:{ct}", "metric": "pearson_r",
                         "value": r_ct, "threshold": None, "passed": None})
        rows += [
            {"method": method, "scope": "overall", "metric": "rmsd", "value": rmsd,
             "threshold": KNOWN_TRUTH_THRESHOLDS.get(method, {}).get("rmsd_max"), "passed": None},
            {"method": method, "scope": "overall", "metric": "mae", "value": mae,
             "threshold": None, "passed": None},
            {"method": method, "scope": "overall", "metric": "pearson_r", "value": overall_r,
             "threshold": KNOWN_TRUTH_THRESHOLDS.get(method, {}).get("pearson_min"), "passed": None},
            {"method": method, "scope": "overall", "metric": "max_row_sum_deviation",
             "value": max_dev, "threshold": 1e-6, "passed": bool(max_dev <= 1e-6)},
        ]
        per_type = pd.DataFrame(per_type_rows)
        entry = {
            "rmsd": rmsd, "mae": mae, "pearson_r": overall_r,
            "max_row_sum_deviation": max_dev, "n_rows": int(len(sub)),
            "per_cell_type": per_type.to_dict(orient="records"),
        }
        if method in KNOWN_TRUTH_THRESHOLDS:
            th = KNOWN_TRUTH_THRESHOLDS[method]
            checks = {
                "rmsd_le_threshold": bool(rmsd <= th["rmsd_max"]),
                "pearson_ge_threshold": bool(overall_r >= th["pearson_min"]),
            }
            if "min_types_pearson_0.60" in th:
                n_ok = int((per_type["pearson_r"] >= th["type_pearson_min"]).sum())
                checks["types_pearson_ge_0.60"] = bool(n_ok >= th["min_types_pearson_0.60"])
                entry["n_types_pearson_ge_0.60"] = n_ok
            entry["checks"] = checks
            entry["status"] = "pass" if all(checks.values()) else "deviation"
            summary["methods"][method] = entry
            # mark overall rows
            for r in rows:
                if r["method"] == method and r["scope"] == "overall":
                    if r["metric"] == "rmsd":
                        r["passed"] = checks["rmsd_le_threshold"]
                    elif r["metric"] == "pearson_r":
                        r["passed"] = checks["pearson_ge_threshold"]
        else:
            summary["methods"][method] = entry
    df = pd.DataFrame(rows)
    summary["status"] = "pass" if all(
        summary["methods"][m].get("status", "pass") == "pass" for m in ("music", "bisque")) else "deviation"
    return df, summary


# The full orchestration entry point (R calls + stats) lives in ``run_deconvolution``.
def run_deconvolution(raw_dir: Path, out_root: Path, work_dir: Path, *, seed: int = 123,
                      reference: str = "Normal") -> dict:
    out_root = Path(out_root)
    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    logs = work_dir / "logs"
    log1 = logs / "deconvolve.log"
    run_r("scripts/joint/deconvolve.R",
          ["--raw-dir", str(raw_dir), "--out-dir", str(out_root), "--work-dir", str(work_dir)],
          log_path=log1, timeout=3600)
    log2 = logs / "known_truth.log"
    run_r("scripts/joint/known_truth.R",
          ["--raw-dir", str(raw_dir), "--out-dir", str(out_root), "--work-dir", str(work_dir),
           "--seed", str(seed)],
          log_path=log2, timeout=3600)

    dec_dir = out_root / "02.Deconvolution"
    kt_dir = out_root / "03.KnownTruth"
    meta = pd.read_csv(dec_dir / "sample_metadata.tsv", sep="\t")
    music = load_proportions(dec_dir / "music_proportions.tsv")
    nnls = load_proportions(dec_dir / "music_proportions_nnls.tsv")
    bisque = load_proportions(dec_dir / "bisque_proportions.tsv")

    reg_music = fit_beta_regression(music, meta)
    reg_nnls = fit_beta_regression(nnls, meta)
    reg_bisque = fit_beta_regression(bisque, meta)
    regressions = {"music": reg_music, "nnls": reg_nnls, "bisque": reg_bisque}
    _tsv(regression_table(regressions), dec_dir / "beta_regression.tsv")
    tut_df, tut_summary = tutorial_comparison(regressions)
    _tsv(tut_df, dec_dir / "tutorial_comparison.tsv")
    write_json(dec_dir / "tutorial_check.json", tut_summary)

    gd_music = group_differences(music, meta, "music", reference)
    gd_bisque = group_differences(bisque, meta, "bisque", reference)
    gd = pd.concat([gd_music, gd_bisque], ignore_index=True)
    _tsv(gd, dec_dir / "group_differences.tsv")

    ag_df, ag_summary = method_agreement(music, bisque)
    _tsv(ag_df, dec_dir / "method_agreement.tsv")
    write_json(dec_dir / "method_agreement.json", ag_summary)

    long_df = pd.read_csv(kt_dir / "known_truth_proportions.tsv", sep="\t")
    kt_df, kt_summary = known_truth_metrics(long_df)
    _tsv(kt_df, kt_dir / "known_truth_metrics.tsv")
    write_json(kt_dir / "known_truth_summary.json", kt_summary)
    write_json(kt_dir / "known_truth_thresholds.json", KNOWN_TRUTH_THRESHOLDS)

    dec_run = read_json(dec_dir / "deconvolution_run.json")
    summary = {
        "contrast": {"reference": reference, "target": target_of(reference)},
        "reference": {
            "genes": dec_run.get("reference_genes"), "cells": dec_run.get("reference_cells"),
            "cell_types": dec_run.get("reference_cell_types"),
        },
        "bulk": {"features": dec_run.get("bulk_features"), "samples": dec_run.get("bulk_samples")},
        "method_agreement": ag_summary,
        "tutorial_check": tut_summary,
        "group_differences": {
            "n_normal": int(((meta["disease_group"] == "Normal")).sum()),
            "n_t2d": int(((meta["disease_group"] == "T2D")).sum()),
            "n_missing_hba1c": int(meta["hba1c"].isna().sum()),
            "music_welch_q_lt_0.05": gd[(gd["method"] == "music") & (gd["welch_q"] < 0.05)]["cell_type"].tolist(),
            "bisque_welch_q_lt_0.05": gd[(gd["method"] == "bisque") & (gd["welch_q"] < 0.05)]["cell_type"].tolist(),
        },
        "known_truth": kt_summary,
        "status": "pass" if (ag_summary["status"] == "pass" and kt_summary["status"] == "pass"
                             and all(m["passed"] for m in tut_summary["methods"].values())) else "deviation",
    }
    write_json(dec_dir / "deconvolution_summary.json", summary)
    return summary
