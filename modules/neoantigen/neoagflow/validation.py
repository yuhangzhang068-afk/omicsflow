"""Public-dataset validation and reproducible gate for NeoAgFlow."""
from __future__ import annotations

import hashlib
import json
import shutil
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .io import load_hla, load_transcripts, load_variants
from .pipeline import build_candidates, run_pipeline


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def _write_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, default=str) + "\n", encoding="utf-8")


def _hash_outputs(out: Path) -> dict[str, str]:
    rels = ["neoantigen_candidates.tsv", "predictions.tsv", "funnel.json", "qc.json",
            "figures/figures_manifest.json"]
    # PDFs carry creation timestamps in metadata; reproducibility is checked on core tables/JSON + PNG figures
    files = sorted((out / "figures").glob("*.png"))
    rels += [f"figures/{p.name}" for p in files]
    return {r: _sha256(out / r) for r in rels if (out / r).exists()}


def _compare_peptide_sets(public_dir: Path, lengths=(8, 9, 10, 11)) -> dict[str, Any]:
    """Peptide generation equivalence vs upstream expected table (no prediction involved)."""
    variants = load_variants(public_dir / "variants.tsv")
    hla = load_hla(public_dir / "hla.tsv")
    transcripts = load_transcripts(public_dir / "transcripts.fa") if (public_dir / "transcripts.fa").exists() else {}
    cand, skipped, stats = build_candidates(variants, hla, transcripts, {}, lengths=tuple(lengths))
    exp = pd.read_csv(public_dir / "expected_reference.tsv", sep="\t", dtype=str)
    exp["peptide_length"] = pd.to_numeric(exp["peptide_length"], errors="coerce")
    exp = exp[exp["peptide_length"].isin(lengths)]
    exp_mut = set(exp["mutant_peptide"].dropna().astype(str))
    gen_mut = set(cand["peptide"]) if not cand.empty else set()
    exp_wt = set(x for x in exp["wt_peptide"].dropna().astype(str) if x and x != "NA")
    gen_wt = set(x for x in (cand["wt_peptide"].dropna().unique() if not cand.empty else []) if x)
    # pVACtools' all_epitopes table includes a few windows that equal the wild-type
    # sequence (e.g. PLLPLLLLL); those are not neoantigens and are excluded from the novel set.
    wt_by_gene = {str(r["gene"]): str(r.get("wildtype_protein") or "") for _, r in variants.iterrows()
                  if str(r.get("wildtype_protein") or "").strip()}
    novel_exp_mut = exp_mut
    if wt_by_gene and "gene" in exp.columns:
        novel_pairs = set()
        for _, r in exp.iterrows():
            pep = str(r.get("mutant_peptide") or "")
            gene = str(r.get("gene") or "")
            if pep and pep not in wt_by_gene.get(gene, ""):
                novel_pairs.add(pep)
        novel_exp_mut = novel_pairs
    overlap_mut = exp_mut & gen_mut
    overlap_novel = novel_exp_mut & gen_mut
    overlap_wt = exp_wt & gen_wt
    per_type = {}
    if not cand.empty and "variant_type" in cand:
        for vt, grp in cand.groupby("variant_type"):
            # expected table has upstream variant type only for pVAC; match by gene here
            per_type[vt] = {"n_generated": int(grp["peptide"].nunique())}
    return {
        "n_expected_mut": len(exp_mut), "n_generated_mut": len(gen_mut),
        "overlap_mut": len(overlap_mut),
        "mutant_recall": round(len(overlap_mut) / len(exp_mut), 4) if exp_mut else None,
        "mutant_precision": round(len(overlap_mut) / len(gen_mut), 4) if gen_mut else None,
        "n_expected_novel_mut": len(novel_exp_mut), "overlap_novel_mut": len(overlap_novel),
        "novel_recall": round(len(overlap_novel) / len(novel_exp_mut), 4) if novel_exp_mut else None,
        "novel_precision": round(len(overlap_novel) / len(gen_mut), 4) if gen_mut else None,
        "missing_mut_examples": sorted(exp_mut - gen_mut)[:10],
        "extra_mut_examples": sorted(gen_mut - exp_mut)[:10],
        "n_expected_wt": len(exp_wt), "n_generated_wt": len(gen_wt),
        "overlap_wt": len(overlap_wt),
        "wt_recall": round(len(overlap_wt) / len(exp_wt), 4) if exp_wt else None,
        "wt_precision": round(len(overlap_wt) / len(gen_wt), 4) if gen_wt else None,
        "skipped": skipped, "variant_stats": stats,
        "by_generated_type": per_type,
    }


def validate_public(public_root: str | Path, out_root: str | Path) -> dict[str, Any]:
    public_root = Path(public_root)
    out_root = Path(out_root)
    out_root.mkdir(parents=True, exist_ok=True)

    # ---------- Dataset 1: Neoantimon public sample, full end-to-end ----------
    neo = public_root / "neoantimon_dhx15"
    out1 = out_root / "neoantimon_dhx15"
    t0 = time.time()
    res1 = run_pipeline(neo / "variants.tsv", neo / "hla.tsv", out1,
                        transcripts_path=neo / "transcripts.fa",
                        expression_path=neo / "expression.tsv",
                        dataset_name="neoantimon_dhx15_public")
    elapsed1 = round(time.time() - t0, 2)
    # reproducibility: rerun into temp dir and compare core output hashes
    with tempfile.TemporaryDirectory(prefix="neoag_repro_") as tmp:
        out1b = Path(tmp) / "run2"
        run_pipeline(neo / "variants.tsv", neo / "hla.tsv", out1b,
                     transcripts_path=neo / "transcripts.fa",
                     expression_path=neo / "expression.tsv",
                     dataset_name="neoantimon_dhx15_public")
        h1 = _hash_outputs(out1)
        h2 = _hash_outputs(out1b)
        diff = [k for k in h1 if h1.get(k) != h2.get(k)]
        diff += [k for k in h2 if k not in h1]
        repro = {"files_compared": len(h1), "files_identical": len(h1) - len(diff),
                 "equal": len(diff) == 0, "different_files": sorted(set(diff))}

    cmp1 = _compare_peptide_sets(neo, lengths=(8, 9, 10, 11))
    hla_input = set(x for v in load_hla(neo / "hla.tsv").values() for x in v)
    exp1 = pd.read_csv(neo / "expected_reference.tsv", sep="\t", dtype=str)
    exp_hla = set(exp1["hla"].dropna().unique())
    hla_check = {"expected_hla": sorted(exp_hla), "input_hla": sorted(hla_input),
                 "expected_subset_of_input": exp_hla.issubset(hla_input)}
    # optional rank correlation between upstream NetMHCpan rank and MHCflurry percentile
    corr = None
    try:
        from scipy.stats import spearmanr
        cand = pd.read_csv(out1 / "neoantigen_candidates.tsv", sep="\t")
        e = exp1.copy()
        e["peptide_length"] = pd.to_numeric(e["peptide_length"], errors="coerce")
        e = e[e["peptide_length"].isin([8, 9, 10, 11])]
        e["reference_mut_rank"] = pd.to_numeric(e["reference_mut_rank"], errors="coerce")
        # map upstream rows by (mutant peptide, hla) and compare with our affinity percentile
        ref_small = e[["mutant_peptide", "hla", "reference_mut_rank"]].drop_duplicates(
            subset=["mutant_peptide", "hla"])
        m = cand.merge(ref_small, left_on=["peptide", "hla"],
                       right_on=["mutant_peptide", "hla"], how="inner")
        m = m.dropna(subset=["reference_mut_rank", "affinity_percentile"])
        if len(m) >= 10:
            rho, p = spearmanr(m["reference_mut_rank"], m["affinity_percentile"])
            corr = {"n_pairs": int(len(m)), "spearman_rho": round(float(rho), 4),
                    "p_value": float(p),
                    "note": "Upstream NetMHCpan rank vs MHCflurry affinity percentile; different models, correlation is descriptive only, not a value-equivalence check."}
    except Exception as exc:
        corr = {"error": str(exc)[:300]}
    # figure counts
    man1 = json.loads((out1 / "figures" / "figures_manifest.json").read_text()) if (out1 / "figures" / "figures_manifest.json").exists() else []
    checks1 = [
        {"id": "pipeline_success", "passed": bool(Path(res1["report"]).exists() and res1["summary"]["n_candidates"] > 0),
         "detail": f"candidates={res1['summary']['n_candidates']}"},
        {"id": "qc_pass", "passed": res1["qc"]["status"] == "PASS", "detail": res1["qc"]["status"]},
        {"id": "mutant_peptide_recall_eq_1", "passed": cmp1["mutant_recall"] == 1.0,
         "detail": f"{cmp1['overlap_mut']}/{cmp1['n_expected_mut']} (recall={cmp1['mutant_recall']})"},
        {"id": "wt_peptide_recall_eq_1", "passed": cmp1["wt_recall"] == 1.0,
         "detail": f"{cmp1['overlap_wt']}/{cmp1['n_expected_wt']} (recall={cmp1['wt_recall']})"},
        {"id": "hla_input_covers_expected", "passed": hla_check["expected_subset_of_input"],
         "detail": f"expected={len(exp_hla)}, input={len(hla_input)}"},
        {"id": "reproducible_core_and_figures", "passed": repro["equal"],
         "detail": f"{repro['files_identical']}/{repro['files_compared']} identical"},
        {"id": "figures_manifest_min_7", "passed": len(man1) >= 7, "detail": f"{len(man1)} figures"},
        {"id": "report_embedded_images_eq_manifest", "passed": (out1 / "report.html").exists() and (out1 / "report.html").read_text().count("data:image/png") == len(man1),
         "detail": f"embedded={out1.joinpath('report.html').read_text().count('data:image/png') if (out1/'report.html').exists() else 0}, manifest={len(man1)}"},
    ]

    # ---------- Dataset 2: pVACtools public test fixture, variant->peptide scope ----------
    pvac = public_root / "pvactools_test"
    cmp2 = _compare_peptide_sets(pvac, lengths=(9, 10))
    exp2 = pd.read_csv(pvac / "expected_reference.tsv", sep="\t", dtype=str)
    exp2["peptide_length"] = pd.to_numeric(exp2["peptide_length"], errors="coerce")
    exp2 = exp2[exp2["peptide_length"].isin([9, 10])]
    variants2 = load_variants(pvac / "variants.tsv", sample_default="pvactools_test")
    hla2 = load_hla(pvac / "hla.tsv")
    cand2, skipped2, stats2 = build_candidates(variants2, hla2, {}, {}, lengths=(9, 10))
    # per upstream variant type recall (expected -> generated); wild-type-equal windows excluded
    wt2 = {str(r["gene"]): str(r.get("wildtype_protein") or "") for _, r in variants2.iterrows()}
    exp2 = exp2.copy()
    exp2["is_novel"] = [str(p) not in wt2.get(str(g), "") for p, g in zip(exp2["mutant_peptide"], exp2["gene"])]
    exp2 = exp2[exp2["is_novel"]]
    type_metrics = {}
    for vt, grp in exp2.groupby("variant_type"):
        e_set = set(grp["mutant_peptide"].dropna().astype(str))
        # map expected rows to gene, then use our candidate peptides of that gene
        genes = set(grp["gene"].dropna().astype(str))
        if not cand2.empty:
            g_set = set(cand2.loc[cand2["gene"].isin(genes), "peptide"])
        else:
            g_set = set()
        ov = len(e_set & g_set)
        type_metrics[vt] = {"n_expected": len(e_set), "n_generated_same_genes": len(g_set),
                            "overlap": ov,
                            "recall": round(ov / len(e_set), 4) if e_set else None}
    missense_ok = type_metrics.get("missense", {}).get("recall") == 1.0
    inframe_rec = [type_metrics.get(k, {}).get("recall") for k in ("inframe_ins", "inframe_del") if k in type_metrics]
    inframe_ok = all(r == 1.0 for r in inframe_rec) if inframe_rec else False
    processed_variants = int(variants2["gene"].notna().sum())
    checks2 = [
        {"id": "all_24_variants_loaded_and_processed", "passed": stats2["n_variants_with_peptides"] == 24,
         "detail": f"with_peptides={stats2['n_variants_with_peptides']}/{processed_variants}; skipped={len(skipped2)}"},
        {"id": "missense_peptide_recall_eq_1", "passed": missense_ok,
         "detail": f"recall={type_metrics.get('missense', {}).get('recall')} ({type_metrics.get('missense', {}).get('overlap')}/{type_metrics.get('missense', {}).get('n_expected')})"},
        {"id": "inframe_indel_peptide_recall_eq_1", "passed": inframe_ok,
         "detail": "; ".join(f"{k}={type_metrics.get(k, {}).get('recall')}" for k in ("inframe_ins", "inframe_del"))},
        {"id": "novel_mutant_peptide_recall_eq_1", "passed": cmp2.get("novel_recall") == 1.0,
         "detail": f"{cmp2.get('overlap_novel_mut')}/{cmp2.get('n_expected_novel_mut')} novel peptides matched (recall={cmp2.get('novel_recall')}, precision={cmp2.get('novel_precision')}; extra windows around indels are kept deliberately)"},
        {"id": "mhcflurry_binding_scope", "passed": False,
         "status": "NOT_EVALUATED",
         "detail": "Upstream fixture uses HLA-E*01:01 / HLA-G*01:09 (non-classical; MHCflurry models do not cover them). Binding prediction is validated end-to-end on the Neoantimon classical-HLA dataset."},
    ]

    ds1_status = "PASS" if all(c["passed"] for c in checks1) else "FAIL"
    ds2_core = [c for c in checks2 if c.get("status") != "NOT_EVALUATED"]
    ds2_status = "PASS_WITH_SCOPE_LIMITATION" if all(c["passed"] for c in ds2_core) else "FAIL"
    report = {
        "status": "PASS" if ds1_status == "PASS" and ds2_status.startswith("PASS") else "FAIL",
        "generated_at_utc": pd.Timestamp.utcnow().isoformat(),
        "datasets": [
            {"id": "neoantimon_dhx15", "status": ds1_status, "elapsed_sec": elapsed1,
             "summary": res1["summary"], "checks": checks1, "peptide_equivalence": cmp1,
             "hla_check": hla_check, "reproducibility": repro, "reference_correlation": corr,
             "report": str((out1 / "report.html"))},
            {"id": "pvactools_test", "status": ds2_status, "checks": checks2,
             "peptide_equivalence": cmp2, "by_variant_type": type_metrics,
             "elapsed_sec": None,
             "note": "Variant-to-peptide generation benchmark only; binding prediction not evaluated because upstream alleles are non-classical."},
        ],
    }
    _write_json(out_root / "validation_report.json", report)
    lines = ["# NeoAgFlow 公开数据集验证报告", "",
             f"- 总状态：**{report['status']}**",
             f"- Neoantimon 数据集状态：**{ds1_status}**（端到端含 MHCflurry 预测，耗时 {elapsed1}s）",
             f"- pVACtools 数据集状态：**{ds2_status}**（变异→肽生成等价性；非经典 HLA 不做结合预测）", "",
             "## Neoantimon DHX15 公开样本（端到端）", "",
             f"- 输入变异：{res1['summary']['n_variants_input']}；可评估：{res1['summary']['n_variants_evaluable']}；唯一突变肽：{res1['summary']['n_unique_peptides']}；肽-HLA 对：{res1['summary']['n_candidates']}",
             f"- 结合肽-HLA 对：{res1['summary']['funnel']['binders_le_500nM_or_rank2']}；强结合：{res1['summary']['funnel']['strong_binders_le_50nM_or_rank05']}",
             f"- 与公开参考表（8–11mer）突变肽：{cmp1['overlap_mut']}/{cmp1['n_expected_mut']}（recall={cmp1['mutant_recall']}，precision={cmp1['mutant_precision']}）",
             f"- 与公开参考表野生型肽：{cmp1['overlap_wt']}/{cmp1['n_expected_wt']}（recall={cmp1['wt_recall']}）",
             f"- 重复运行核心输出/图件哈希一致：{repro['equal']}（{repro['files_identical']}/{repro['files_compared']}）", ""]
    for c in checks1:
        lines.append(f"- [{'x' if c['passed'] else ' '}] {c['id']}: {c['detail']}")
    if corr and "spearman_rho" in corr:
        lines += ["", f"- 参考 NetMHCpan rank vs MHCflurry percentile Spearman ρ = {corr['spearman_rho']}（n={corr['n_pairs']}；不同模型，仅描述性，不作数值等同判定）。"]
    lines += ["", "## pVACtools 公开测试夹具（24 个变异：missense / FS / inframe indel）", "",
              f"- 成功生成肽的变异：{stats2['n_variants_with_peptides']}/{processed_variants}",
              f"- 总体 9/10mer 突变肽 overlap：{cmp2['overlap_mut']}/{cmp2['n_expected_mut']}（recall={cmp2['mutant_recall']}，precision={cmp2['mutant_precision']}）",
              f"- 去除与野生型序列相同的窗口后（novel）：{cmp2['overlap_novel_mut']}/{cmp2['n_expected_novel_mut']}（recall={cmp2['novel_recall']}，precision={cmp2['novel_precision']}）"]
    for vt, m in type_metrics.items():
        lines.append(f"  - {vt}: {m['overlap']}/{m['n_expected']}（recall={m['recall']}）")
    lines.append("- 结合预测：未评估（上游夹具只用 HLA-E*01:01 / HLA-G*01:09，MHCflurry 不支持；结合预测由 Neoantimon 数据集端到端验证）。")
    lines += ["", "## 检查项", ""]
    for c in checks2:
        status = c.get("status", "PASS" if c["passed"] else "FAIL")
        lines.append(f"- [{status}] {c['id']}: {c['detail']}")
    (out_root / "validation_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # per-dataset gate view so <dataset>/ is a self-contained deliverable directory
    ds1_report = {
        "dataset": "neoantimon_dhx15",
        "status": ds1_status,
        "generated_at_utc": report["generated_at_utc"],
        "elapsed_sec": elapsed1,
        "checks": checks1,
        "reproducibility": repro,
        "peptide_equivalence": {k: cmp1[k] for k in ("n_expected_mut", "n_generated_mut", "overlap_mut",
                                                     "mutant_recall", "mutant_precision",
                                                     "n_expected_wt", "overlap_wt", "wt_recall")},
    }
    _write_json(out1 / "validation_report.json", ds1_report)
    ds1_md = ["# 门禁报告：neoantimon_dhx15（端到端）", "",
              f"- 状态：**{ds1_status}**",
              f"- 耗时：{elapsed1} s",
              f"- 报告：report.html；图件：{len(man1)} 张（manifest 与内嵌一致：{checks1[-1]['passed']}）", ""]
    for c in checks1:
        ds1_md.append(f"- [{'x' if c['passed'] else ' '}] {c['id']}: {c['detail']}")
    (out1 / "validation_report.md").write_text("\n".join(ds1_md) + "\n", encoding="utf-8")
    from .deliver import update_gate_status
    update_gate_status(out1, ds1_status)
    return report