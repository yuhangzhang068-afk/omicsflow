"""Gene set registry (OP 2.4): Hallmark + GO (MSigDB C5) offline collections for human and mouse.

Every collection/version/licence/checksum lives in ``omicsflow/datasets/genesets_registry.json``.
Bundled files (all below the repository's 2 MB per-file limit) are resolved from
``omicsflow/datasets/``; GO BP (4.9–5.1 MB) is downloaded on demand into ``.cache/genesets/`` and
verified against the registry's sha256. KEGG is **not** bundled or downloaded because of its
licence (academic use via KEGG; commercial use needs a licence from Pathway Solutions;
redistribution restricted) — a local GMT the user is entitled to use can still be passed with
``--gmt``.
"""

from __future__ import annotations

import hashlib
import json
import os
import tempfile
import urllib.request
from pathlib import Path

from .errors import OmicsFlowError, Severity

DATASETS = Path(__file__).resolve().parent / "datasets"
REGISTRY_PATH = DATASETS / "genesets_registry.json"
GENESETS_SCHEMA = "omicsflow.genesets/1"
COLLECTION_IDS = ("hallmark", "go:cc", "go:mf", "go:bp", "kegg")


class GenesetError(OmicsFlowError, RuntimeError):
    """Raised when a gene set cannot be resolved, is missing, or is blocked by its licence."""

    code = "E_GENESET"
    severity = Severity.NEEDS_HUMAN
    hint = "运行 `omicsflow genesets list` 查看可用基因集；go:bp 需先 `omicsflow genesets fetch go:bp --organism mouse|human`"


def load_registry() -> dict:
    return json.loads(REGISTRY_PATH.read_text(encoding="utf-8"))


def cache_dir() -> Path:
    """Where non-bundled fetchable GMT files are cached (repo-local ``.cache/genesets``)."""
    override = os.environ.get("OMICSFLOW_GENESETS_DIR")
    if override:
        return Path(override)
    return Path(__file__).resolve().parents[1] / ".cache" / "genesets"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _metadata(collection: str, collection_name: str, coll: dict, organism: str, entry: dict,
              path_name: str, *, registered: bool = True) -> dict:
    return {
        "registered": registered,
        "collection": collection,
        "collection_name": collection_name,
        "organism": organism,
        "label": entry["label"],
        "file": path_name,
        "release": entry["release"],
        "sha256": entry["sha256"],
        "bytes": entry["bytes"],
        "n_gene_sets": entry["n_gene_sets"],
        "licence": coll.get("licence"),
        "licence_url": coll.get("licence_url") or load_registry().get("licence_url"),
        "source_url": entry.get("url"),
        "bundled": bool(entry.get("bundled")),
        "retrieved": entry.get("retrieved"),
    }


def list_gene_sets() -> list[dict]:
    """Rows for ``omicsflow genesets list``: availability, version, licence."""
    registry = load_registry()
    rows: list[dict] = []
    for collection, coll in registry["collections"].items():
        organisms = coll.get("organisms") or {}
        if not organisms:
            rows.append({
                "collection": collection, "collection_name": coll["name"], "organism": None,
                "label": coll["name"], "release": None, "file": None,
                "bundled": False, "fetchable": False, "available": False,
                "bytes": None, "n_gene_sets": None, "licence": coll.get("licence"),
                "note": coll.get("note"),
            })
            continue
        for organism, entry in organisms.items():
            path = (DATASETS / entry["file"]) if entry.get("bundled") else (cache_dir() / Path(entry["file"]).name)
            rows.append({
                "collection": collection, "collection_name": coll["name"], "organism": organism,
                "label": entry["label"], "release": entry["release"], "file": Path(entry["file"]).name,
                "bundled": bool(entry.get("bundled")), "fetchable": bool(entry.get("fetchable")),
                "available": path.is_file(), "bytes": entry["bytes"], "n_gene_sets": entry["n_gene_sets"],
                "licence": coll.get("licence"), "note": coll.get("note"),
            })
    return rows


def _lookup(collection: str, organism: str) -> tuple[dict, dict, dict, Path]:
    registry = load_registry()
    coll = registry["collections"].get(collection)
    if coll is None:
        raise GenesetError(f"不支持的基因集 {collection!r}（可选：{', '.join(registry['collections'])}）",
                           hint="运行 `omicsflow genesets list` 查看可用基因集")
    if not coll.get("organisms"):
        raise GenesetError(
            f"基因集 {collection}（{coll['name']}）不内置也不自动下载：{coll.get('note') or ''}".rstrip("："),
            hint="把你有权使用的本地 GMT 用 `omicsflow enrichment --gmt <文件>` 或 project.yaml 的 enrichment.gmt 接入",
        )
    entry = coll["organisms"].get(organism)
    if entry is None:
        raise GenesetError(f"基因集 {collection} 没有 {organism} 的条目（可选：{', '.join(coll['organisms'])}）")
    path = (DATASETS / entry["file"]) if entry.get("bundled") else (cache_dir() / Path(entry["file"]).name)
    return coll, entry, registry, path


def resolve_gene_set(collection: str, organism: str) -> dict:
    """Resolve a registered collection + organism to a verified local GMT path and metadata."""
    coll, entry, _, path = _lookup(collection, organism)
    if not path.is_file():
        if entry.get("fetchable"):
            raise GenesetError(
                f"基因集 {collection}（{organism}）尚未下载：{path.name} 不在 {path.parent}",
                hint=f"运行 `omicsflow genesets fetch {collection} --organism {organism}`"
                     f"（约 {entry['bytes'] / 1e6:.1f} MB，下载后校验 sha256）",
            )
        raise GenesetError(f"内置基因集 {collection}（{organism}）文件缺失：{path.name}",
                           hint="检查 omicsflow/datasets/ 是否完整")
    digest = _sha256(path)
    if digest != entry["sha256"]:
        raise GenesetError(f"基因集文件校验失败（sha256 不符）：{path.name}",
                           hint="删掉后重新获取（bundled 文件请重新检出仓库；go:bp 用 genesets fetch 重下）")
    return {"path": path, "metadata": _metadata(collection, coll["name"], coll, organism, entry, path.name)}


def describe_gene_set(gmt: str | Path) -> dict:
    """Metadata for any local GMT (registered or user supplied, e.g. a licensed KEGG file)."""
    path = Path(gmt)
    if not path.is_file():
        raise GenesetError(f"找不到 GMT 文件：{gmt}")
    digest = _sha256(path)
    try:
        lines = [line for line in path.read_text(encoding="utf-8", errors="replace").splitlines() if line.strip()]
    except OSError as exc:
        raise GenesetError(f"GMT 文件读取失败：{exc}") from exc
    if not lines:
        raise GenesetError(f"GMT 文件为空：{path.name}")
    registry = load_registry()
    for collection, coll in registry["collections"].items():
        for organism, entry in (coll.get("organisms") or {}).items():
            if entry.get("sha256") == digest:
                return _metadata(collection, coll["name"], coll, organism, entry, path.name)
    return {
        "registered": False,
        "collection": None,
        "collection_name": None,
        "organism": None,
        "label": None,
        "file": path.name,
        "release": None,
        "sha256": digest,
        "bytes": path.stat().st_size,
        "n_gene_sets": len(lines),
        "licence": None,
        "licence_url": None,
        "source_url": None,
        "bundled": False,
        "retrieved": None,
    }


def fetch_gene_set(collection: str, organism: str, *, dest: str | Path | None = None) -> Path:
    """Download a non-bundled, fetchable collection into the cache and verify its sha256."""
    coll, entry, _, path = _lookup(collection, organism)
    if dest is not None:
        path = Path(dest) / Path(entry["file"]).name
    if path.is_file():
        if _sha256(path) == entry["sha256"]:
            return path
        raise GenesetError(f"缓存里的基因集文件校验失败：{path}",
                           hint="删除该文件后重新运行 `omicsflow genesets fetch`")
    if not entry.get("fetchable"):
        raise GenesetError(f"基因集 {collection}（{organism}）不提供自动下载",
                           hint="内置文件随仓库分发；缺失时请重新检出 omicsflow/datasets/")
    path.parent.mkdir(parents=True, exist_ok=True)
    url = entry["url"]
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=path.name + ".", suffix=".tmp", delete=False) as tmp:
        tmp_path = Path(tmp.name)
    try:
        with urllib.request.urlopen(url, timeout=120) as response, tmp_path.open("wb") as handle:
            while True:
                chunk = response.read(1 << 20)
                if not chunk:
                    break
                handle.write(chunk)
        digest = _sha256(tmp_path)
        if digest != entry["sha256"]:
            raise GenesetError(f"下载的基因集文件校验失败（sha256 不符）：{url}",
                               hint="网络传输不完整或上游文件已变化；请重试或检查登记表")
        os.replace(tmp_path, path)
    finally:
        if tmp_path.exists():
            tmp_path.unlink()
    return path


def format_gene_sets(rows: list[dict], *, as_json: bool = False) -> str:
    if as_json:
        return json.dumps(rows, ensure_ascii=False, indent=2)
    lines = []
    for row in rows:
        org = row["organism"] or "-"
        state = "可用" if row["available"] else ("需 fetch（需联网）" if row["fetchable"] else "不可用（受许可能力限制）")
        size = f"{row['bytes'] / 1e6:.2f} MB" if row["bytes"] else "—"
        count = row["n_gene_sets"] if row["n_gene_sets"] is not None else "—"
        lines.append(f"{row['collection']:<9} {org:<6} 版本 {row['release'] or '—':<10} "
                     f"{count} 个基因集  {size:<10} {state}")
    lines.append("")
    lines.append("许可：Hallmark / GO（MSigDB）CC BY 4.0；KEGG 受版权保护，不内置、不自动下载（用 --gmt 指定你有权使用的本地文件）。")
    return "\n".join(lines)


def cmd_genesets(args) -> int:
    action = getattr(args, "genesets_command", None) or "list"
    if action == "list":
        print(format_gene_sets(list_gene_sets(), as_json=getattr(args, "json", False)))
        return 0
    collection = args.collection
    organism = getattr(args, "organism", None) or "mouse"
    if action == "show":
        resolved = resolve_gene_set(collection, organism)
        print(json.dumps({**resolved["metadata"], "path": str(resolved["path"])}, ensure_ascii=False, indent=2))
        return 0
    if action == "fetch":
        path = fetch_gene_set(collection, organism, dest=getattr(args, "out", None))
        entry = _lookup(collection, organism)[1]
        print(f"[genesets] {collection}（{organism}）已就绪：{path}（{entry['bytes']} 字节，sha256 校验通过，"
              f"{entry['n_gene_sets']} 个基因集，release {entry['release']}）")
        return 0
    raise GenesetError(f"未知的 genesets 操作：{action}")