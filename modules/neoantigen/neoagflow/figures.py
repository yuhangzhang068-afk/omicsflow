"""Publication-style figure suite for NeoAgFlow outputs."""
from __future__ import annotations

import base64
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from omicsflow import theme

PALETTE = {
    "navy": theme.categorical(0), "teal": theme.categorical(2), "gold": theme.categorical(4),
    "orange": theme.categorical(1), "red": theme.up_color(), "grey": theme.neutral_color(),
    "light": theme.color("grid"), "purple": theme.categorical(3),
}
COLORS = [PALETTE["navy"], PALETTE["teal"], PALETTE["orange"], PALETTE["gold"],
          PALETTE["purple"], PALETTE["grey"], PALETTE["red"]]


def _style():
    theme.apply_rcparams(plt)
    plt.rcParams["pdf.fonttype"] = 42


def _save(fig, out: Path, stem: str) -> tuple[str, str]:
    out.mkdir(parents=True, exist_ok=True)
    png = out / f"{stem}.png"
    pdf = out / f"{stem}.pdf"
    fig.savefig(png, dpi=300)
    fig.savefig(pdf, metadata={"Producer": "NeoAgFlow", "Creator": "NeoAgFlow"})
    plt.close(fig)
    return png.name, pdf.name


def _meta(fid, png, pdf, title, caption, how, n, test="descriptive") -> dict:
    return {"id": fid, "file_png": png, "file_pdf": pdf, "title": title,
            "caption_zh": caption, "how_to_read_zh": how, "n": int(n), "test": test}


def make_figures(out_dir: str | Path) -> list[dict]:
    _style()
    out = Path(out_dir)
    figdir = out / "figures"
    cand = pd.read_csv(out / "neoantigen_candidates.tsv", sep="\t")
    funnel = json.loads((out / "funnel.json").read_text())
    manifest: list[dict] = []

    # 1. funnel
    labels = ["Input variants", "Evaluable variants", "Novel peptides", "Peptide-HLA pairs",
              "Binders", "Strong binders", "Presentation+"]
    keys = ["input_variants", "evaluable_variants", "unique_mutant_peptides", "peptide_hla_pairs",
            "binders_le_500nM_or_rank2", "strong_binders_le_50nM_or_rank05", "presentation_positive"]
    vals = [int(funnel.get(k, 0)) for k in keys]
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    y = np.arange(len(labels))[::-1]
    bars = ax.barh(y, vals, color=[PALETTE["navy"], PALETTE["navy"], PALETTE["teal"],
                                   PALETTE["teal"], PALETTE["orange"], PALETTE["red"], PALETTE["purple"]],
                   height=0.62)
    ax.set_yticks(y); ax.set_yticklabels(labels)
    ax.set_xlabel("Count")
    ax.set_title("Neoantigen candidate funnel")
    maxv = max(vals + [1])
    for b, v in zip(bars, vals):
        ax.text(b.get_width() + maxv * 0.01, b.get_y() + b.get_height() / 2, f"{v:,}",
                va="center", fontsize=8.5, color=theme.color("ink"))
    ax.set_xlim(0, maxv * 1.16)
    ax.grid(axis="x", color=theme.color("grid"), linewidth=0.6)
    ax.set_axisbelow(True)
    png, pdf = _save(fig, figdir, "F1_candidate_funnel")
    manifest.append(_meta("F1_candidate_funnel", png, pdf, "Neoantigen 候选漏斗",
                          "从输入变异到肽-HLA 对、结合肽与递呈阳性的逐步数量；阈值：强结合 IC50≤50 nM 或 percentile≤0.5，结合 IC50≤500 nM 或 percentile≤2。",
                          "条形长度表示每一步保留数量，最上层为输入变异，逐级过滤；数值仅反映本数据集实际输出。", vals[0], "counts"))

    # 2. variant landscape / QC
    qc = json.loads((out / "qc.json").read_text())
    vtypes = qc.get("variants_by_type", {})
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.0))
    ax = axes[0]
    if vtypes:
        ks = list(vtypes.keys()); vs = [int(vtypes[k]) for k in ks]
        ax.bar(range(len(ks)), vs, color=COLORS[:len(ks)], width=0.6)
        ax.set_xticks(range(len(ks))); ax.set_xticklabels([str(k)[:10] for k in ks], rotation=20, ha="right")
        for i, v in enumerate(vs):
            ax.text(i, v + max(vs) * 0.02, str(v), ha="center", fontsize=8)
        ax.set_ylabel("Variants"); ax.set_ylim(0, max(vs) * 1.2 + 0.1)
    ax.set_title("Variant type composition")
    ax = axes[1]
    vaf = pd.to_numeric(cand["vaf"], errors="coerce").dropna() if "vaf" in cand else pd.Series(dtype=float)
    if len(vaf):
        ax.hist(vaf, bins=min(12, max(3, len(vaf))), color=PALETTE["teal"], edgecolor="white")
        ax.set_xlabel("Tumor VAF"); ax.set_ylabel("Variants (unique)"); ax.axvline(0.1, color=PALETTE["red"], ls="--", lw=1)
        ax.text(0.1, ax.get_ylim()[1] * 0.92, " VAF 0.1", color=PALETTE["red"], fontsize=7.5)
    else:
        ax.text(0.5, 0.5, "VAF not provided", ha="center", va="center", transform=ax.transAxes)
    ax.set_title("Tumor VAF distribution")
    fig.tight_layout()
    png, pdf = _save(fig, figdir, "F2_variant_qc")
    manifest.append(_meta("F2_variant_qc", png, pdf, "变异类型与 VAF 质控",
                          "左：输入变异按变异类型计数；右：可评估变异的肿瘤 VAF 分布（虚线为 0.1 参考线）。",
                          "左图用于检查变异类型构成与不可评估比例；右图用于判断支持 reads 的等位基因分数是否偏低。", len(cand), "descriptive"))

    # 3. mutant vs WT affinity scatter
    fig, ax = plt.subplots(figsize=(5.6, 4.8))
    sub = cand.copy()
    sub["wt_aff"] = pd.to_numeric(sub["wt_affinity_nM"], errors="coerce").clip(lower=1)
    sub["mut_aff"] = pd.to_numeric(sub["affinity_nM"], errors="coerce").clip(lower=1)
    s = sub.dropna(subset=["wt_aff", "mut_aff"])
    if not s.empty:
        bcol = s["binding_class"].map({"strong": PALETTE["red"], "weak": PALETTE["orange"], "non": PALETTE["grey"]})
        ax.scatter(s["wt_aff"], s["mut_aff"], c=bcol, s=18, alpha=0.75, edgecolor="none")
        lo, hi = 1, max(s["wt_aff"].max(), s["mut_aff"].max()) * 1.2
        ax.plot([lo, hi], [lo, hi], color=theme.neutral_color(), ls="--", lw=0.9)
        ax.axhline(500, color=PALETTE["navy"], ls=":", lw=0.9); ax.axvline(500, color=PALETTE["navy"], ls=":", lw=0.9)
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
        top5 = s.sort_values("score", ascending=False).drop_duplicates(subset=["peptide"]).head(5)
        for _, r in top5.iterrows():
            ax.annotate(f"{r['peptide']}", (r["wt_aff"], r["mut_aff"]), xytext=(4, 3),
                        textcoords="offset points", fontsize=6.8, color=theme.color("ink"))
    ax.set_xlabel("Wild-type peptide IC50 (nM, log)"); ax.set_ylabel("Mutant peptide IC50 (nM, log)")
    ax.set_title("Mutant vs wild-type binding")
    fig.tight_layout()
    png, pdf = _save(fig, figdir, "F3_mutant_vs_wt_affinity")
    manifest.append(_meta("F3_mutant_vs_wt_affinity", png, pdf, "突变肽与野生型肽结合亲和力对照",
                          "每个点为一个肽-HLA 对，横轴为野生型肽 IC50，纵轴为突变肽 IC50；下方/右侧点表示突变肽结合更强（数值越低越好）；虚线为 500 nM 阈值。",
                          "点落在对角线下方说明突变增强了结合；标签为综合评分最高的前 5 个肽；缺失野生型配对时该点不显示。", len(s), "descriptive"))

    # 4. top candidate HLA heatmap (affinity percentile)
    top = cand.sort_values(["rank"]).drop_duplicates(subset=["peptide"]).head(20).copy()
    pv = top.pivot_table(index="peptide", columns="hla", values="affinity_percentile", aggfunc="min")
    fig, ax = plt.subplots(figsize=(max(4.8, 1.2 + 0.85 * len(pv.columns)), max(3.2, 0.28 * len(pv.index) + 1.4)))
    if not pv.empty:
        data = np.log10(pd.to_numeric(pv.stack(), errors="coerce").clip(lower=0.01).to_numpy()).reshape(pv.shape)
        im = ax.imshow(data, cmap=theme.continuous_cmap().reversed(), aspect="auto")
        ax.set_xticks(range(len(pv.columns))); ax.set_xticklabels(pv.columns, rotation=35, ha="right", fontsize=7.5)
        ax.set_yticks(range(len(pv.index))); ax.set_yticklabels(pv.index, fontsize=7)
        cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
        cb.set_label("log10 affinity percentile")
    ax.set_title("Top candidate binding across HLA alleles")
    fig.tight_layout()
    png, pdf = _save(fig, figdir, "F4_top_candidates_hla_heatmap")
    manifest.append(_meta("F4_top_candidates_hla_heatmap", png, pdf, "候选肽在不同 HLA 下的结合谱",
                          "行：综合评分前 20 的突变肽（按肽去重）；列：样本 HLA 等位基因；颜色为 MHCflurry affinity percentile 的 log10 转换，越亮/越低表示百分位越低（结合预测越好）。",
                          "纵向比较可看出一个肽是否只在少数 HLA 上结合；空白表示该样本未携带该 HLA 或无预测。", len(top), "descriptive"))

    # 5. ranked top candidates stacked score components
    top15 = cand.head(15).iloc[::-1]
    fig, ax = plt.subplots(figsize=(7.2, max(3.2, 0.32 * len(top15) + 1.2)))
    labels = [f"{r['peptide']} · {r['hla'].replace('HLA-', '')}" for _, r in top15.iterrows()]
    comps = [("score_affinity", "Affinity"), ("score_presentation", "Presentation"),
             ("score_selectivity", "Selectivity"), ("score_expression", "Expression"),
             ("score_vaf", "VAF"), ("score_manufacturability", "Sequence")]
    left = np.zeros(len(top15))
    cols = [PALETTE["navy"], PALETTE["teal"], PALETTE["orange"], PALETTE["gold"], PALETTE["purple"], theme.color("grid")]
    for (col, name), c in zip(comps, cols):
        vals = top15[col].fillna(0).astype(float).to_numpy() if col in top15 else np.zeros(len(top15))
        ax.barh(range(len(top15)), vals, left=left, color=c, label=name, height=0.7)
        left += vals
    ax.set_yticks(range(len(top15))); ax.set_yticklabels(labels, fontsize=7)
    ax.set_xlabel("Weighted score (0-1)"); ax.set_xlim(0, max(1.0, left.max() * 1.05))
    ax.legend(ncol=3, fontsize=6.4, frameon=False, loc="lower right")
    ax.set_title("Top ranked neoantigen candidates")
    fig.tight_layout()
    png, pdf = _save(fig, figdir, "F5_ranked_candidates")
    manifest.append(_meta("F5_ranked_candidates", png, pdf, "综合评分前 15 的候选新抗原",
                          "横条为加权综合评分（亲和力 0.40、递呈 0.20、突变选择性 0.15、表达 0.10、VAF 0.05、序列可制造性 0.10），颜色为各分项贡献。",
                          "条越长表示综合优先级越高；颜色组成显示该候选的优势来源，不代表实验验证的免疫原性。", len(top15), "ranked_score"))

    # 6. percentile distribution + expression vs VAF
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.0))
    ax = axes[0]
    pcts = pd.to_numeric(cand["affinity_percentile"], errors="coerce").dropna()
    if len(pcts):
        ax.hist(pcts.clip(upper=10), bins=20, color=PALETTE["teal"], edgecolor="white")
        ax.axvline(0.5, color=PALETTE["red"], ls="--", lw=1); ax.axvline(2.0, color=PALETTE["orange"], ls="--", lw=1)
        ax.set_xlabel("Affinity percentile (clipped at 10)"); ax.set_ylabel("Peptide-HLA pairs")
    ax.set_title("Binding percentile distribution")
    ax = axes[1]
    xv = pd.to_numeric(cand["expression_tpm"], errors="coerce")
    yv = pd.to_numeric(cand["vaf"], errors="coerce")
    m = xv.notna() & yv.notna()
    if m.any():
        col = cand.loc[m, "binding_class"].map({"strong": PALETTE["red"], "weak": PALETTE["orange"], "non": PALETTE["grey"]})
        ax.scatter(np.log10(xv[m] + 1), yv[m], c=col, s=16, alpha=0.75, edgecolor="none")
        ax.set_xlabel("log10(expression TPM + 1)"); ax.set_ylabel("Tumor VAF")
    else:
        ax.text(0.5, 0.5, "Expression/VAF unavailable", ha="center", va="center", transform=ax.transAxes)
    ax.set_title("Expression vs clonality")
    fig.tight_layout()
    png, pdf = _save(fig, figdir, "F6_percentile_expression_vaf")
    manifest.append(_meta("F6_percentile_expression_vaf", png, pdf, "结合百分位与表达/VAF 分布",
                          "左：全部肽-HLA 对的亲和力百分位分布，虚线为 0.5% 与 2% 阈值；右：表达量（log10 TPM+1）与肿瘤 VAF 的散点，颜色表示结合等级。",
                          "左图看整体预测强度；右图用于筛选既高表达又有足够克隆分数的候选，灰色为弱/非结合。", len(cand), "descriptive"))

    # 7. allele binder counts
    fig, ax = plt.subplots(figsize=(5.8, 3.2))
    grp = cand.groupby(["hla", "binding_class"]).size().unstack(fill_value=0)
    for cls in ["strong", "weak", "non"]:
        if cls not in grp:
            grp[cls] = 0
    x = np.arange(len(grp))
    bottom = np.zeros(len(grp))
    for cls, col in [("strong", PALETTE["red"]), ("weak", PALETTE["orange"]), ("non", PALETTE["grey"])]:
        vals = grp[cls].to_numpy()
        ax.bar(x, vals, bottom=bottom, color=col, label=cls.capitalize(), width=0.62)
        bottom += vals
    ax.set_xticks(x); ax.set_xticklabels([h.replace("HLA-", "") for h in grp.index], rotation=30, ha="right", fontsize=7.5)
    ax.set_ylabel("Peptide-HLA pairs"); ax.legend(frameon=False, fontsize=7.5)
    ax.set_title("Binding calls by HLA allele")
    fig.tight_layout()
    png, pdf = _save(fig, figdir, "F7_binding_by_hla")
    manifest.append(_meta("F7_binding_by_hla", png, pdf, "各 HLA 等位基因的结合肽计数",
                          "按 HLA 分组的强结合（红）、弱结合（橙）与非结合（灰）肽-HLA 对数量。",
                          "用于识别哪些 HLA 贡献了主要候选；高度集中在少数等位基因可能提示样本 HLA 输入或预测范围的影响。", len(cand), "counts"))

    (figdir / "figures_manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return manifest