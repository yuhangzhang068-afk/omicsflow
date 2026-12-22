#!/usr/bin/env python3
"""Download the extra MSigDB gene-set collections listed in
``omicsflow/datasets/extra_genesets_registry.json`` into ``.cache/genesets/``.

Collections: GO BP (also referenced by ``genesets_registry.json``), Reactome and
WikiPathways (human + mouse). KEGG is deliberately not offered because of its
licence restrictions. With ``--with-ppi`` it also builds a compact, symbol-mapped
mouse STRING v12.0 PPI cache (combined_score >= 700) from the public STRING
download files. Every file is checked against the registered sha256/byte count
before it replaces the cached file; already-valid files are skipped so the script
is idempotent. No data file is written into the repository tree.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import sys
import tempfile
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
REGISTRY = REPO_ROOT / "omicsflow" / "datasets" / "extra_genesets_registry.json"
DEFAULT_DEST = REPO_ROOT / ".cache" / "genesets"


def load_registry(path: Path = REGISTRY) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify(path: Path, entry: dict) -> tuple[bool, str]:
    if not path.is_file():
        return False, "missing"
    size = path.stat().st_size
    if size != int(entry["bytes"]):
        return False, f"size {size} != {entry['bytes']}"
    digest = sha256_file(path)
    if digest != entry["sha256"]:
        return False, f"sha256 {digest[:12]}... != {entry['sha256'][:12]}..."
    lines = [line for line in path.read_text(encoding="utf-8", errors="replace").splitlines() if line.strip()]
    if len(lines) != int(entry["n_gene_sets"]):
        return False, f"gene sets {len(lines)} != {entry['n_gene_sets']}"
    return True, "ok"


def fetch_one(url: str, dest: Path, timeout: int = 180) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=dest.parent, prefix=dest.name + ".", suffix=".tmp")
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "wb") as handle, urllib.request.urlopen(url, timeout=timeout) as response:
            while True:
                chunk = response.read(1 << 20)
                if not chunk:
                    break
                handle.write(chunk)
        os.replace(tmp_path, dest)
    finally:
        if tmp_path.exists():
            tmp_path.unlink()


def verify_ppi(path: Path, entry: dict) -> tuple[bool, str]:
    if not path.is_file():
        return False, "missing"
    size = path.stat().st_size
    if size != int(entry["bytes"]):
        return False, f"size {size} != {entry['bytes']}"
    digest = sha256_file(path)
    if digest != entry["sha256"]:
        return False, f"sha256 {digest[:12]}... != {entry['sha256'][:12]}..."
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        if header[:3] != ["gene_a", "gene_b", "score"]:
            return False, f"unexpected header {header[:3]}"
        n_edges = sum(1 for line in handle if line.strip())
    if n_edges != int(entry["n_edges"]):
        return False, f"edges {n_edges} != {entry['n_edges']}"
    return True, "ok"


def build_string_ppi(organism: str, entry: dict, dest: Path, *, force: bool = False) -> int:
    """Build the compact symbol-mapped STRING edge cache for one organism."""
    target = dest / Path(entry["file"]).name
    if not force and entry.get("sha256"):
        ok, reason = verify_ppi(target, entry)
        if ok:
            print(f"[ok] string:{organism:<6} {target.name}（已存在，sha256 校验通过，"
                  f"{entry['n_edges']} 条边，score>={entry['min_combined_score']}）")
            return 0
        if target.is_file():
            print(f"[note] string:{organism} 现有缓存未通过校验（{reason}），重新构建")
    dest.mkdir(parents=True, exist_ok=True)
    tmp_dir = Path(tempfile.mkdtemp(dir=dest, prefix=".string_"))
    info_path = tmp_dir / "protein.info.txt.gz"
    links_path = tmp_dir / "protein.links.txt.gz"
    try:
        print(f"[get] string:{organism} {entry['info_url']}")
        fetch_one(entry["info_url"], info_path, timeout=600)
        print(f"[get] string:{organism} {entry['links_url']}（约 75 MB，请稍候）")
        fetch_one(entry["links_url"], links_path, timeout=1200)
        mapping: dict[str, str] = {}
        with gzip.open(info_path, "rt", encoding="utf-8", errors="replace") as handle:
            header = handle.readline().rstrip("\n").split("\t")
            id_col = header.index(entry.get("info_id_column", "#string_protein_id"))
            name_col = header.index(entry.get("info_name_column", "preferred_name"))
            for line in handle:
                parts = line.rstrip("\n").split("\t")
                if len(parts) <= max(id_col, name_col):
                    continue
                mapping[parts[id_col]] = parts[name_col]
        min_score = int(entry["min_combined_score"])
        edges: dict[tuple[str, str], int] = {}
        with gzip.open(links_path, "rt", encoding="utf-8", errors="replace") as handle:
            header = handle.readline().rstrip("\n").split()
            p1_col = header.index("protein1")
            p2_col = header.index("protein2")
            score_col = header.index("combined_score")
            for line in handle:
                parts = line.split()
                if len(parts) <= max(p1_col, p2_col, score_col):
                    continue
                score = int(parts[score_col])
                if score < min_score:
                    continue
                gene_a = mapping.get(parts[p1_col], "")
                gene_b = mapping.get(parts[p2_col], "")
                if not gene_a or not gene_b or gene_a == gene_b:
                    continue
                if gene_a > gene_b:
                    gene_a, gene_b = gene_b, gene_a
                key = (gene_a, gene_b)
                if score > edges.get(key, -1):
                    edges[key] = score
        fd, tmp_name = tempfile.mkstemp(dir=dest, prefix=target.name + ".", suffix=".tmp")
        os.close(fd)
        tmp_target = Path(tmp_name)
        try:
            with open(tmp_target, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz:
                gz.write(b"gene_a\tgene_b\tscore\n")
                for (gene_a, gene_b), score in sorted(edges.items()):
                    gz.write(f"{gene_a}\t{gene_b}\t{score}\n".encode("utf-8"))
            os.replace(tmp_target, target)
        finally:
            if tmp_target.exists():
                tmp_target.unlink()
    finally:
        for leftover in tmp_dir.glob("*"):
            leftover.unlink(missing_ok=True)
        tmp_dir.rmdir()
    digest = sha256_file(target)
    print(f"[built] string:{organism} {target.name}：{len(edges)} 条边，{target.stat().st_size} 字节，"
          f"sha256={digest}")
    if entry.get("sha256"):
        entry = dict(entry)
        entry["sha256"] = digest
        entry["bytes"] = target.stat().st_size
        entry["n_edges"] = len(edges)
        ok, reason = verify_ppi(target, entry)
        if not ok:
            print(f"[fail] string:{organism} 自检失败：{reason}", file=sys.stderr)
            return 1
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--collections", nargs="+", default=None,
                        help="基因集集合（默认全部：go:bp reactome wikipathways）")
    parser.add_argument("--organism", choices=["mouse", "human", "both"], default="both",
                        help="物种（默认 both）")
    parser.add_argument("--dest", type=Path, default=DEFAULT_DEST,
                        help="下载目录（默认仓库内 .cache/genesets）")
    parser.add_argument("--force", action="store_true", help="忽略已缓存的有效文件并重新下载")
    parser.add_argument("--with-ppi", action="store_true",
                        help="同时构建/校验 STRING 小鼠 PPI 紧凑缓存（公开 protein.links v12.0，score>=700）")
    args = parser.parse_args(argv)

    registry = load_registry()
    collections = registry["collections"]
    names = list(args.collections) if args.collections else list(collections)
    unknown = [name for name in names if name not in collections]
    if unknown:
        print(f"[fetch_extra_genesets] 未登记的集合：{', '.join(unknown)}（可选：{', '.join(collections)}）",
              file=sys.stderr)
        return 2
    organisms = ["mouse", "human"] if args.organism == "both" else [args.organism]

    failures = 0
    downloaded = 0
    for collection in names:
        block = collections[collection]
        for organism in organisms:
            entry = block["organisms"][organism]
            target = args.dest / Path(entry["file"]).name
            ok, reason = verify(target, entry)
            if ok and not args.force:
                print(f"[ok] {collection:<12} {organism:<6} {target.name}（已存在，sha256 校验通过，"
                      f"{entry['bytes']} 字节，{entry['n_gene_sets']} 个基因集）")
                continue
            try:
                fetch_one(entry["url"], target)
            except Exception as exc:  # noqa: BLE001 - report the failing URL and keep going
                failures += 1
                print(f"[fail] {collection} {organism}: 下载失败 {entry['url']}：{type(exc).__name__}: {exc}",
                      file=sys.stderr)
                continue
            ok, reason = verify(target, entry)
            if not ok:
                failures += 1
                print(f"[fail] {collection} {organism}: 校验失败（{reason}）：{target}", file=sys.stderr)
                target.unlink(missing_ok=True)
                continue
            downloaded += 1
            print(f"[get] {collection:<12} {organism:<6} {target.name}（{entry['bytes']} 字节，"
                  f"{entry['n_gene_sets']} 个基因集，sha256 校验通过）")

    if args.with_ppi:
        ppi_block = (registry.get("protein_interactions") or {}).get("string") or {}
        for organism in organisms:
            entry = (ppi_block.get("organisms") or {}).get(organism)
            if entry is None:
                print(f"[skip] string:{organism} 未在登记表中（仅登记了 "
                      f"{', '.join((ppi_block.get('organisms') or {}).keys()) or '无'}）")
                continue
            failures += build_string_ppi(organism, entry, args.dest, force=args.force)

    print(f"[fetch_extra_genesets] 新下载 {downloaded} 个文件，失败 {failures} 个；目录 {args.dest}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
