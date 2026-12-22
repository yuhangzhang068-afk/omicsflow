"""Cell composition per sample and Beta-Binomial sample-level test.

When each group has >=3 samples, per-cell-type counts are modelled with a Beta-Binomial GLM
(sample as the unit, group indicator as fixed effect, overdispersion estimated) and a LRT
(BH adjusted). With <3 samples per group no test is run: descriptive only (pre-registered).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import betaln, expit
from scipy.stats import chi2

from .common import bh_adjust

MIN_SAMPLES_PER_GROUP = 3


def _betabinom_nll(params, y, n, x):
    a, b, logit_rho = params
    logit_rho = float(np.clip(logit_rho, -10, 10))
    rho = 1.0 / (1.0 + np.exp(-logit_rho))
    rho = float(np.clip(rho, 1e-5, 0.999))
    p = expit(a + b * x)
    alpha = p * (1.0 / rho - 1.0) + 1e-8
    beta = (1.0 - p) * (1.0 / rho - 1.0) + 1e-8
    ll = betaln(y + alpha, n - y + beta) - betaln(alpha, beta)
    return -float(np.sum(ll))


def beta_binomial_test(y_ref, n_ref, y_tgt, n_tgt) -> dict:
    """LRT for group effect in a Beta-Binomial GLM (y successes out of n trials)."""
    y = np.asarray(list(y_ref) + list(y_tgt), dtype=float)
    n = np.asarray(list(n_ref) + list(n_tgt), dtype=float)
    x = np.asarray([0.0] * len(y_ref) + [1.0] * len(y_tgt), dtype=float)
    p0 = np.clip((y.sum() + 0.5) / (n.sum() + 1.0), 1e-4, 1 - 1e-4)
    init_full = [np.log(p0 / (1 - p0)), 0.0, 0.0]
    init_null = [np.log(p0 / (1 - p0)), 0.0]
    bounds = [(-15, 15), (-15, 15), (-10, 10)]
    try:
        res_full = minimize(_betabinom_nll, init_full, args=(y, n, x), method="L-BFGS-B", bounds=bounds)
        res_null = minimize(lambda q: _betabinom_nll([q[0], 0.0, q[1]], y, n, x), init_null,
                            method="L-BFGS-B", bounds=[(-15, 15), (-10, 10)])
        if not (res_full.success and res_null.success):
            return {"ok": False, "reason": "optimizer did not converge"}
        lr = 2.0 * (res_null.fun - res_full.fun)
        if lr < 0:
            lr = 0.0
        pval = float(chi2.sf(lr, 1))
        return {"ok": True, "beta": float(res_full.x[1]), "intercept": float(res_full.x[0]),
                "dispersion": float(1.0 / (1.0 + np.exp(-np.clip(res_full.x[2], -10, 10)))),
                "lrt": float(lr), "pvalue": pval}
    except Exception as exc:  # noqa: BLE001
        return {"ok": False, "reason": type(exc).__name__}


def run_composition(adata, cell_types: pd.Series, group_col: str | None,
                    reference: str | None = None, target: str | None = None) -> tuple[dict, dict]:
    cell_types = pd.Series(cell_types, index=adata.obs_names).astype(str)
    samples = adata.obs["sample"].astype(str)
    groups = adata.obs[group_col].astype(str) if (group_col and group_col in adata.obs.columns) else pd.Series("NA", index=adata.obs_names)
    df = pd.DataFrame({"sample": samples, "group": groups, "cell_type": cell_types})
    table = df.groupby(["sample", "group", "cell_type"], observed=True).size().reset_index(name="n_cells")
    totals = table.groupby(["sample", "group"])["n_cells"].transform("sum")
    table["proportion"] = (table["n_cells"] / totals).round(8)
    table = table.sort_values(["sample", "cell_type"]).reset_index(drop=True)

    info = {"tested": False, "method": "beta-binomial GLM (sample-level, LRT, BH)", "warnings": []}
    test_cols = ["cell_type", "n_samples_ref", "n_samples_target", "mean_prop_ref", "mean_prop_target",
                 "log2_fold_change", "beta", "pvalue", "padj", "direction", "tested", "note"]
    test_table = pd.DataFrame(columns=test_cols)
    groups_per_sample = df.drop_duplicates("sample").set_index("sample")["group"]
    levels = sorted(groups_per_sample.unique())

    if group_col is None or len(levels) < 2:
        info["reason"] = "no group column or fewer than 2 groups: descriptive only"
        test_table.loc[0, ["cell_type", "tested", "note"]] = ["all", False, info["reason"]]
        info["warnings"].append({
            "code": "W_SMALL_GROUP_N", "level": "yellow",
            "zh": "无分组或分组水平不足，细胞比例仅描述，不做统计检验。",
            "en": "No group column or fewer than 2 groups; composition is descriptive only.",
        })
        return {"composition": table, "composition_test": test_table}, info

    if reference is None or target is None:
        if len(levels) == 2:
            reference, target = levels[0], levels[1]
        else:
            reference, target = levels[0], levels[1]
    ref_samples = [s for s in groups_per_sample.index if groups_per_sample[s] == reference]
    tgt_samples = [s for s in groups_per_sample.index if groups_per_sample[s] == target]
    n_ref, n_tgt = len(ref_samples), len(tgt_samples)
    if n_ref < MIN_SAMPLES_PER_GROUP or n_tgt < MIN_SAMPLES_PER_GROUP:
        info["reason"] = (f"fewer than {MIN_SAMPLES_PER_GROUP} samples per group "
                          f"({reference}={n_ref}, {target}={n_tgt}); descriptive only")
        test_table.loc[0, ["cell_type", "tested", "note"]] = ["all", False, info["reason"]]
        info["warnings"].append({
            "code": "W_SMALL_GROUP_N", "level": "yellow",
            "zh": f"每组样本数不足 3（{reference}={n_ref}, {target}={n_tgt}）：细胞比例仅描述，不做统计检验。",
            "en": f"Fewer than 3 samples per group ({reference}={n_ref}, {target}={n_tgt}); composition is descriptive only.",
        })
        return {"composition": table, "composition_test": test_table}, info

    sample_totals = table.groupby("sample")["n_cells"].sum()
    rows = []
    pvals = []
    for ct in sorted(df["cell_type"].unique()):
        if ct in ("未注释", "Unannotated"):
            continue
        piv = table[table["cell_type"] == ct].set_index("sample")["n_cells"]
        y_ref = [int(piv.get(s, 0)) for s in ref_samples]
        n_ref_tot = [int(sample_totals.get(s, 0)) for s in ref_samples]
        y_tgt = [int(piv.get(s, 0)) for s in tgt_samples]
        n_tgt_tot = [int(sample_totals.get(s, 0)) for s in tgt_samples]
        if sum(y_ref) + sum(y_tgt) == 0:
            rows.append({"cell_type": ct, "n_samples_ref": n_ref, "n_samples_target": n_tgt,
                         "mean_prop_ref": 0.0, "mean_prop_target": 0.0, "log2_fold_change": np.nan,
                         "beta": np.nan, "pvalue": np.nan, "padj": np.nan, "direction": "ns",
                         "tested": False, "note": "cell type absent in both groups"})
            pvals.append(np.nan)
            continue
        res = beta_binomial_test(y_ref, n_ref_tot, y_tgt, n_tgt_tot)
        mean_ref = float(np.mean(np.divide(y_ref, n_ref_tot)))
        mean_tgt = float(np.mean(np.divide(y_tgt, n_tgt_tot)))
        lfc = float(np.log2((mean_tgt + 1e-9) / (mean_ref + 1e-9)))
        if res.get("ok"):
            rows.append({"cell_type": ct, "n_samples_ref": n_ref, "n_samples_target": n_tgt,
                         "mean_prop_ref": round(mean_ref, 6), "mean_prop_target": round(mean_tgt, 6),
                         "log2_fold_change": round(lfc, 6), "beta": round(res["beta"], 6),
                         "pvalue": res["pvalue"], "padj": np.nan, "direction": None,
                         "tested": True, "note": f"dispersion={res['dispersion']:.4f}"})
            pvals.append(res["pvalue"])
        else:
            rows.append({"cell_type": ct, "n_samples_ref": n_ref, "n_samples_target": n_tgt,
                         "mean_prop_ref": round(mean_ref, 6), "mean_prop_target": round(mean_tgt, 6),
                         "log2_fold_change": round(lfc, 6), "beta": np.nan,
                         "pvalue": np.nan, "padj": np.nan, "direction": "NA",
                         "tested": False, "note": res.get("reason", "failed")})
            pvals.append(np.nan)
    qvals = bh_adjust(pvals)
    for i, row in enumerate(rows):
        row["padj"] = round(float(qvals[i]), 6) if np.isfinite(qvals[i]) else np.nan
        if row["tested"] and np.isfinite(row["padj"]):
            row["direction"] = ("up" if row["log2_fold_change"] > 0 else "down") if row["padj"] < 0.05 else "ns"
        elif row["direction"] is None:
            row["direction"] = "NA"
    test_table = pd.DataFrame(rows, columns=test_cols)
    info.update({
        "tested": bool(test_table["tested"].any()),
        "reference": reference, "target": target,
        "n_samples_ref": n_ref, "n_samples_target": n_tgt,
        "n_cell_types_tested": int(test_table["tested"].sum()),
        "n_significant": int((test_table["direction"].isin(["up", "down"])).sum()) if len(test_table) else 0,
    })
    return {"composition": table, "composition_test": test_table}, info