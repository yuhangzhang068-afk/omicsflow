from pathlib import Path

import pandas as pd

from neoagflow.io import load_hla, load_transcripts, load_variants, translate_orf
from neoagflow.peptides import apply_variant, generate_peptides, peptide_properties
from neoagflow.pipeline import build_candidates

ROOT = Path(__file__).resolve().parents[1]
PUB = ROOT / "data" / "public"


def test_translate_orf_picks_longest_orf():
    # short uORF (ATG AAA TAA) followed by long ORF
    nt = "ATGAAATAA" + "ATG" + "AAA" * 20 + "TAA"
    prot, start = translate_orf(nt)
    assert start == 9
    assert len(prot) == 21


def test_annovar_nonsynonymous_not_synonymous():
    v = load_variants(PUB / "neoantimon_dhx15" / "variants.tsv")
    counts = v["variant_type"].value_counts().to_dict()
    assert counts.get("missense") == 3
    assert counts.get("synonymous") == 1


def test_neoantimon_peptide_equivalence_exact():
    d = PUB / "neoantimon_dhx15"
    v = load_variants(d / "variants.tsv")
    h = load_hla(d / "hla.tsv")
    t = load_transcripts(d / "transcripts.fa")
    cand, skipped, stats = build_candidates(v, h, t, {}, lengths=(8, 9, 10, 11))
    exp = pd.read_csv(d / "expected_reference.tsv", sep="\t", dtype=str)
    exp["peptide_length"] = pd.to_numeric(exp["peptide_length"], errors="coerce")
    exp = exp[exp["peptide_length"].isin([8, 9, 10, 11])]
    exp_mut = set(exp["mutant_peptide"].dropna())
    gen_mut = set(cand["peptide"])
    assert stats["n_unique_mutant_peptides"] == 114
    assert gen_mut == exp_mut
    assert len(skipped) == 4


def test_pvac_inframe_and_position_range():
    d = PUB / "pvactools_test"
    v = load_variants(d / "variants.tsv", sample_default="pvactools_test")
    r = v[v["gene"] == "RBM47"].iloc[0]
    assert str(r["protein_position"]) == "495-502"
    peps = generate_peptides(r["wildtype_protein"], r["variant_type"],
                             r["protein_change"], r["protein_position"], lengths=(9, 10))
    names = {p["peptide"] for p in peps}
    assert {"ASAAAAAAAV", "SAAAAAAAV", "SAAAAAAAVI"} <= names


def test_pvac_novel_recall_all_types():
    d = PUB / "pvactools_test"
    v = load_variants(d / "variants.tsv", sample_default="pvactools_test")
    h = load_hla(d / "hla.tsv")
    cand, skipped, stats = build_candidates(v, h, {}, {}, lengths=(9, 10))
    assert stats["n_variants_with_peptides"] == 24
    assert not skipped
    exp = pd.read_csv(d / "expected_reference.tsv", sep="\t", dtype=str)
    exp["peptide_length"] = pd.to_numeric(exp["peptide_length"], errors="coerce")
    exp = exp[exp["peptide_length"].isin([9, 10])]
    wt = {r["gene"]: r["wildtype_protein"] for _, r in v.iterrows()}
    novel = {p for p, g in zip(exp["mutant_peptide"], exp["gene"])
             if str(p) not in wt.get(str(g), "")}
    gen = set(cand["peptide"])
    assert len(novel) == 420
    assert novel <= gen


def test_variant_application_edges():
    wt = "MPLLPLLLLLGAS"
    # L/LLP: replace residue 2 (L) with LLP
    a = apply_variant(wt, "inframe_ins", "L/LLP", "2", "")
    assert a["mutant"].startswith("MLLP")
    # -/L insertion
    b = apply_variant(wt, "inframe_ins", "-/L", "3", "")
    assert len(b["mutant"]) == len(wt) + 1
    # E/- deletion empties alt
    c = apply_variant("MEPK", "inframe_del", "E/-", "2", "")
    assert c["mutant"] == "MPK"


def test_peptide_properties_basic():
    props = peptide_properties("AAIRAVIQI")
    assert abs(props["gravy"] - 1.6778) < 1e-3
    assert props["net_charge"] == 1.0
    assert props["cysteine_count"] == 0


def test_mhcflurry_predict_known_epitope():
    from neoagflow.predict import predict_peptide_hla
    df, meta = predict_peptide_hla(["GILGFVFTL"], ["HLA-A*02:01"])
    assert meta["installed"] is True
    assert len(df) == 1
    assert df.iloc[0]["peptide"] == "GILGFVFTL"
    assert float(df.iloc[0]["affinity_nM"]) < 500
    assert str(df.iloc[0]["predictor"]).startswith("MHCflurry")


def test_adapter_input_dir_resolution_and_missing_files():
    from neoagflow.cli import _resolve_inputs

    class Args:
        input = str(PUB / "neoantimon_dhx15")
        variants = hla = transcripts = expression = None

    variants, hla, transcripts, expression = _resolve_inputs(Args)
    assert Path(variants).name == "variants.tsv"
    assert Path(hla).name == "hla.tsv"
    assert Path(transcripts).name == "transcripts.fa"
    assert Path(expression).name == "expression.tsv"

    class Bare:
        input = None
        variants = hla = transcripts = expression = None

    import pytest
    with pytest.raises(ValueError):
        _resolve_inputs(Bare())


def test_delivery_contract_files_and_gate_update(tmp_path):
    import json as _json
    from neoagflow.deliver import update_gate_status, write_delivery

    out = tmp_path / "run"
    (out / "figures").mkdir(parents=True)
    (out / "report.html").write_text(
        '<img src="data:image/png;base64,AAAA"><img src="data:image/png;base64,BBBB">', encoding="utf-8")
    for name in ("neoantigen_candidates.tsv", "top_candidates.tsv", "predictions.tsv"):
        (out / name).write_text("col\n1\n", encoding="utf-8")
    for name, text in (("summary.json", "{}"), ("qc.json", "{}"), ("funnel.json", "{}"),
                       ("run_manifest.json", "{}")):
        (out / name).write_text(text, encoding="utf-8")
    fig_manifest = [
        {"id": "F1_candidate_funnel", "file_png": "F1_candidate_funnel.png",
         "file_pdf": "F1_candidate_funnel.pdf", "title": "t", "caption_zh": "c",
         "how_to_read_zh": "h", "n": 1, "test": "counts"},
        {"id": "F2_variant_qc", "file_png": "F2_variant_qc.png",
         "file_pdf": "F2_variant_qc.pdf", "title": "t", "caption_zh": "c",
         "how_to_read_zh": "h", "n": 1, "test": "counts"},
    ]
    (out / "figures" / "figures_manifest.json").write_text(_json.dumps(fig_manifest), encoding="utf-8")
    for f in fig_manifest:
        (out / "figures" / f["file_png"]).write_bytes(b"png")
        (out / "figures" / f["file_pdf"]).write_bytes(b"pdf")

    delivery = write_delivery(out, dataset_name="synthetic", summary={"n_candidates": 3},
                              qc={"status": "PASS"}, provenance={"version": "0.1.0"},
                              fig_manifest=fig_manifest)
    assert (out / "tables" / "neoantigen_candidates.tsv").is_file()
    assert (out / "tables" / "top_candidates.tsv").is_file()
    assert (out / "tables" / "predictions.tsv").is_file()
    roles = {f["path"]: f["role"] for f in delivery["files"]}
    assert roles["report.html"] == "report"
    assert "delivery.json" not in roles  # the manifest does not hash itself
    assert roles["module_card.json"] == "module_card"
    assert roles["figures/F1_candidate_funnel.png"] == "figure_png"
    assert roles["figures/F1_candidate_funnel.pdf"] == "figure_pdf"
    assert delivery["counts"]["figures_png"] == 2
    assert delivery["checks"]["embedded_png"] == 2
    assert delivery["checks"]["embedded_equals_manifest"] is True

    card = _json.loads((out / "module_card.json").read_text(encoding="utf-8"))
    assert card["id"] == "neoantigen"
    assert card["gate_status"] == "NOT_EVALUATED"
    assert card["preview_image"] == "figures/F1_candidate_funnel.png"
    for key in ("id", "title", "summary", "inputs", "outputs", "gate_status",
                "preview_image", "data_sources", "limits"):
        assert key in card

    # gate updates module card status and refreshes delivery hashes for the new card
    update_gate_status(out, "PASS")
    card = _json.loads((out / "module_card.json").read_text(encoding="utf-8"))
    assert card["gate_status"] == "PASS"
    delivery2 = _json.loads((out / "delivery.json").read_text(encoding="utf-8"))
    sha = {f["path"]: f["sha256"] for f in delivery2["files"]}
    import hashlib
    assert sha["module_card.json"] == hashlib.sha256(
        (out / "module_card.json").read_bytes()).hexdigest()
