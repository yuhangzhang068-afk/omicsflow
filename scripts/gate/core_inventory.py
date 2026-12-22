"""Inventory matrix package evidence without inferring correctness from file counts."""
import argparse
import csv
from pathlib import Path

import yaml

EVIDENCE = {
    "amplicon": {
        2:"sample_metadata", 4:"feature_table", 6:"taxonomy_summary", 9:"taxonomy_summary",
        11:"Phylum_relative", 14:"Family_relative", 15:"Genus_relative",
        17:"matrix_relative_Genus", 19:"top10_Genus", 20:"Genus_relative",
        21:"alpha_diversity", 22:"alpha_index_chao1", 23:"alpha_index_simpson",
        24:"alpha_index_shannon", 25:"alpha_index_observed", 26:"alpha_index_pielou_e",
        27:"alpha_index_dominance", 28:"alpha_index_goods_coverage", 29:"rarefaction_curve",
        30:"feature_rank_curve", 31:"alpha_tests_kruskal", 32:"distance_bray_curtis",
        33:"pcoa_bray_curtis_coords", 36:"pcoa_jaccard_coords", 37:"nmds_bray_curtis_coords",
        38:"dca_coords", 39:"sample_upgma_merges", 40:"distance_heatmap_orders",
        41:"permanova", 42:"beta_stats", 43:"beta_test_summary", 44:"beta_test_summary",
        45:"ancombc", 46:"maaslin2", 50:"aldex2", 51:"consensus", 52:"da_effect_matrix",
        53:"da_consensus_hits", 57:"group_summary", 63:"taxa_spearman_rho",
        65:"sample_upgma_order", 83:"venn_regions", 84:"feature_sharing_patterns",
        85:"env_assoc_overview_matrix", 86:"sequencing_depth", 87:"feature_table_even",
        88:"feature_prevalence_distribution",
    },
    "rnaseq": {
        8:"normalised_counts", 10:"normalised_counts", 12:"cross_contrast_gene_status",
        14:"cross_contrast_primary_sets", 16:"go_classification_counts",
        22:"pathway_activity", 24:"T01_immune_scores_ssgsea",
        25:"T01_phenotype_variables", 26:"oof_predictions", 32:"module_assignments",
        33:"module_trait_correlation", 34:"module_M1_turquoise_hub_edgelist",
        35:"joint_factors",
    },
}


def inventory(modality, root):
    if not (root / "delivery.json").is_file():
        raise ValueError(f"Missing delivery.json in {root}")
    card = Path(__file__).resolve().parents[2] / "docs/parity" / f"items_{modality}.yaml"
    files = {}
    for p in sorted(root.rglob("*.tsv")):
        if {"inputs", "reference", "crosscheck_pack"}.intersection(p.relative_to(root).parts):
            continue
        if p.stat().st_size:
            files.setdefault(p.stem, p.relative_to(root))
    for item in yaml.safe_load(card.read_text())["items"]:
        key = item["id"]
        match = files.get(EVIDENCE[modality].get(int(key[2:])))
        yield key, item["name"], "候选证据" if match else "待核", match or ""


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for modality in EVIDENCE:
        parser.add_argument("--" + modality, type=Path, required=True)
    args = parser.parse_args()
    import sys
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["id", "分析项", "核查状态", "包内候选表"])
    for modality, root in vars(args).items():
        writer.writerows(inventory(modality, root))
