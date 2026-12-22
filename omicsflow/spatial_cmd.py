"""CLI handler for ``omicsflow spatial``."""
from __future__ import annotations

import json
import sys
from pathlib import Path


def cmd_spatial(args) -> int:
    try:
        from .spatial.pipeline import run_spatial
    except ModuleNotFoundError as exc:
        print(f"[omicsflow] spatial 需要 T7 依赖环境（.venv-sc）：{exc}", file=sys.stderr)
        return 3
    summary = run_spatial(
        input_path=args.input,
        out_dir=args.out,
        name=args.name,
        annotations=args.annotations,
        reference=args.reference,
        cluster_key=args.cluster_key,
        n_clusters=args.n_clusters,
        seed=args.seed,
        subsample=args.subsample,
        marker_genes=args.marker_genes,
        n_top_genes=args.n_top_genes,
        n_pcs=args.n_pcs,
        dataset_name=args.dataset_name,
        dataset_source=args.dataset_source,
        dataset_license=args.dataset_license,
        dataset_id=args.dataset_id,
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0