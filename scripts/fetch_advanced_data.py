#!/usr/bin/env python3
"""Fetch advanced-analysis prior networks (CollecTRI) into .cache/advanced_data/.

The downloaded TSVs are large and are intentionally NOT committed.  This script
records source URL, release/retrieval date, license and checksum metadata into
``omicsflow/datasets/advanced_data_registry.json`` and returns a JSON summary.

Usage:
    python3 scripts/fetch_advanced_data.py [--organisms human mouse] [--force] [--timeout 180]

If the network is unreachable the script leaves any existing cached file intact,
records ``validated: false`` plus the error in the registry and returns a
non-zero exit code while still printing an explicit "unverified" report.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import sys
import urllib.request
from datetime import date
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
REGISTRY_PATH = REPO_ROOT / "omicsflow" / "datasets" / "advanced_data_registry.json"
CACHE_DIR = REPO_ROOT / ".cache" / "advanced_data"

ORGANISMS = {
    "human": 9606,
    "mouse": 10090,
}
FIELDS = "source_genesymbol,target_genesymbol,is_stimulation,is_inhibition,curation_effort"


def _base_url(organism_code: int) -> str:
    return (f"https://omnipathdb.org/interactions?datasets=collectri&genesymbols=1"
            f"&organisms={organism_code}&fields={FIELDS}")


def _base_registry() -> dict:
    organisms = {}
    for name, code in ORGANISMS.items():
        organisms[name] = {
            "label": f"CollecTRI {name} ({'Homo sapiens' if name == 'human' else 'Mus musculus'})",
            "file": f"collectri_{name}.tsv",
            "organism_code": code,
            "url": _base_url(code),
            "release": "OmniPath live snapshot (CollecTRI)",
            "retrieved": None,
            "validated": False,
            "sha256": None,
            "bytes": None,
            "n_edges": None,
            "n_tfs": None,
            "n_targets": None,
        }
    return {
        "schema": "omicsflow.advanced_data/1",
        "generated": date.today().isoformat(),
        "note": ("Large advanced-analysis priors are cached under .cache/advanced_data/ and are not committed. "
                 "Each cached file is verified by sha256/bytes before use; if unavailable the corresponding "
                 "analysis family degrades gracefully and reports the missing network in its summary."),
        "datasets": {
            "collectri": {
                "name": "CollecTRI TF-target prior network (decoupleR)",
                "description": ("Curated transcription-factor target network with activation/repression mode; "
                                "used for TF activity (ULM/WME)."),
                "reference": ("Muller-Dott S, Tsirvoulis G, Seifert M, Turei D, Saez-Rodriguez J. "
                              "Expanding the coverage of regulons from high-confidence prior knowledge for "
                              "accurate estimation of transcription factor activities. Nucleic Acids Research "
                              "(2023) 51(20):10934-10949. doi:10.1093/nar/gkad841"),
                "source": ("OmniPath interactions REST API (datasets=collectri, genesymbols=1, "
                           "fields=source_genesymbol,target_genesymbol,is_stimulation,is_inhibition,curation_effort)"),
                "source_url": ("https://omnipathdb.org/interactions?datasets=collectri&genesymbols=1"
                               "&fields=source_genesymbol,target_genesymbol,is_stimulation,is_inhibition,curation_effort"),
                "upstream_repo": "https://github.com/saezlab/CollecTRI",
                "license": ("CollecTRI regulons are freely available for research use (saezlab/CollecTRI README); "
                            "repository code is GPL-3.0; constituent resources retain their original licenses "
                            "(pypath resources.json); data redistributed via OmniPath"),
                "license_url": "https://github.com/saezlab/CollecTRI/blob/main/LICENSE",
                "terms_url": "https://omnipathdb.org/info",
                "cache_dir": ".cache/advanced_data",
                "not_committed": True,
                "file_pattern": "collectri_<organism>.tsv",
                "columns": ["source", "target", "mor", "mode", "confidence"],
                "field_notes": {
                    "source": "TF gene symbol (OmniPath source_genesymbol)",
                    "target": "target gene symbol (OmniPath target_genesymbol)",
                    "mor": "mode of regulation: +1 activation (is_stimulation), -1 repression (is_inhibition)",
                    "mode": "activation or repression derived from mor",
                    "confidence": "OmniPath curation_effort used as confidence/evidence strength proxy (default 1.0)",
                },
                "organisms": organisms,
            }
        },
    }


def _load_registry() -> dict:
    if REGISTRY_PATH.is_file():
        try:
            data = json.loads(REGISTRY_PATH.read_text(encoding="utf-8"))
            if isinstance(data, dict) and isinstance(data.get("datasets"), dict):
                return data
        except Exception:  # noqa: BLE001 - regenerate a clean registry below
            pass
    return _base_registry()


def _write_registry(registry: dict) -> None:
    REGISTRY_PATH.parent.mkdir(parents=True, exist_ok=True)
    REGISTRY_PATH.write_text(json.dumps(registry, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _fetch_collectri(organism: str, timeout: int) -> bytes:
    organism_code = ORGANISMS[organism]
    url = _base_url(organism_code)
    request = urllib.request.Request(url, headers={"User-Agent": "omicsflow-fetch-advanced-data/1"})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        if getattr(response, "status", 200) != 200:
            raise RuntimeError(f"HTTP {response.status}")
        return response.read()


def _parse_collectri(payload: bytes) -> tuple[list[dict], int, int, int]:
    text = payload.decode("utf-8-sig")
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    if not reader.fieldnames:
        raise ValueError("empty TSV response")
    fieldnames = set(reader.fieldnames)
    raw_mode = {"source_genesymbol", "target_genesymbol"} <= fieldnames
    standard_mode = {"source", "target"} <= fieldnames
    if not raw_mode and not standard_mode:
        raise ValueError(f"missing columns in CollecTRI response: {sorted(fieldnames)}")
    rows: dict[tuple[str, str], dict] = {}
    for raw in reader:
        if raw_mode:
            source = (raw.get("source_genesymbol") or "").strip()
            target = (raw.get("target_genesymbol") or "").strip()
        else:
            source = (raw.get("source") or "").strip()
            target = (raw.get("target") or "").strip()
        if not source or not target:
            continue
        if raw_mode:
            stim = str(raw.get("is_stimulation") or "").strip().lower() in {"true", "1", "yes", "t"}
            inhib = str(raw.get("is_inhibition") or "").strip().lower() in {"true", "1", "yes", "t"}
            mor = -1.0 if (inhib and not stim) else 1.0
            effort = raw.get("curation_effort")
        else:
            mode = str(raw.get("mode") or "").strip().lower()
            try:
                mor_value = float(raw.get("mor"))
            except (TypeError, ValueError):
                mor_value = None
            if mor_value is not None and mor_value != 0:
                mor = 1.0 if mor_value > 0 else -1.0
            elif mode in {"repression", "inhibition", "inhibitory", "negative", "-1"}:
                mor = -1.0
            else:
                mor = 1.0
            effort = raw.get("confidence") if raw.get("confidence") not in (None, "") else raw.get("curation_effort")
        confidence = 1.0
        if effort not in (None, "", "NA", "NaN"):
            try:
                confidence = float(effort)
            except (TypeError, ValueError):
                confidence = 1.0
        key = (source, target)
        if key not in rows:
            rows[key] = {
                "source": source,
                "target": target,
                "mor": mor,
                "mode": "repression" if mor < 0 else "activation",
                "confidence": confidence,
            }
    ordered = [rows[key] for key in sorted(rows)]
    tfs = {row["source"] for row in ordered}
    targets = {row["target"] for row in ordered}
    return ordered, len(tfs), len(targets), len(ordered)


def _write_network_tsv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["source", "target", "mor", "mode", "confidence"],
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({
                "source": row["source"], "target": row["target"],
                "mor": int(row["mor"]) if float(row["mor"]).is_integer() else row["mor"],
                "mode": row["mode"], "confidence": row["confidence"],
            })
    tmp.replace(path)


def _lookup_github_version(timeout: int) -> dict:
    url = "https://api.github.com/repos/saezlab/CollecTRI/commits?per_page=1"
    try:
        request = urllib.request.Request(url, headers={
            "User-Agent": "omicsflow-fetch-advanced-data/1",
            "Accept": "application/vnd.github+json",
        })
        with urllib.request.urlopen(request, timeout=min(timeout, 20)) as response:
            payload = json.loads(response.read().decode("utf-8"))
        if payload:
            commit = payload[0]
            return {
                "repo": "saezlab/CollecTRI",
                "latest_commit": str(commit.get("sha", "")) or None,
                "latest_commit_date": (commit.get("commit", {}).get("author", {}) or {}).get("date"),
            }
    except Exception:  # noqa: BLE001 - version lookup is best-effort metadata only
        return {}
    return {}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Fetch CollecTRI TF-target networks into .cache/advanced_data/")
    parser.add_argument("--organisms", nargs="+", choices=sorted(ORGANISMS), default=["human", "mouse"])
    parser.add_argument("--force", action="store_true", help="re-download even if a cached file exists")
    parser.add_argument("--timeout", type=int, default=180)
    args = parser.parse_args(argv)

    registry = _load_registry()
    dataset = registry.setdefault("datasets", {}).setdefault("collectri", _base_registry()["datasets"]["collectri"])
    organisms_entry = dataset.setdefault("organisms", {})
    dataset["source_url"] = dataset.get("source_url") or _base_url(ORGANISMS["human"]).split("&organisms=")[0]
    dataset["cache_dir"] = ".cache/advanced_data"
    dataset["not_committed"] = True
    retrieved = date.today().isoformat()
    report: dict = {
        "script": "scripts/fetch_advanced_data.py",
        "dataset": "collectri",
        "cache_dir": ".cache/advanced_data",
        "retrieved": retrieved,
        "source_url": dataset.get("source_url"),
        "license": dataset.get("license"),
        "license_url": dataset.get("license_url"),
        "organisms": {},
    }
    all_ok = True
    for organism in args.organisms:
        entry = organisms_entry.setdefault(organism, _base_registry()["datasets"]["collectri"]["organisms"][organism])
        entry["url"] = _base_url(ORGANISMS[organism])
        dest = CACHE_DIR / f"collectri_{organism}.tsv"
        result = {
            "file": f"collectri_{organism}.tsv",
            "cache_path": f".cache/advanced_data/collectri_{organism}.tsv",
            "url": entry["url"],
            "organism_code": ORGANISMS[organism],
            "retrieved": retrieved,
            "validated": False,
            "status": "unverified",
        }
        try:
            if dest.is_file() and not args.force:
                payload = dest.read_bytes()
                rows, n_tfs, n_targets, n_edges = _parse_collectri(payload)
                status = "cached_reused"
                payload_for_hash = payload
                # Reuse existing hashes if present and matching; otherwise recompute.
                if not (entry.get("sha256") == hashlib.sha256(payload).hexdigest()):
                    _write_network_tsv(dest, rows)
                    payload_for_hash = dest.read_bytes()
            else:
                payload = _fetch_collectri(organism, timeout=args.timeout)
                rows, n_tfs, n_targets, n_edges = _parse_collectri(payload)
                _write_network_tsv(dest, rows)
                payload_for_hash = dest.read_bytes()
                status = "downloaded"
                payload = payload_for_hash
            # Verify by re-parsing the written file (round-trip check).
            verify_rows, v_tfs, v_targets, v_edges = _parse_collectri(dest.read_bytes())
            if v_edges < 1 or v_edges != len(verify_rows):
                raise ValueError("written CollecTRI file failed verification")
            digest = hashlib.sha256(dest.read_bytes()).hexdigest()
            size = dest.stat().st_size
            entry.update({
                "file": f"collectri_{organism}.tsv",
                "organism_code": ORGANISMS[organism],
                "url": entry["url"],
                "release": entry.get("release") or "OmniPath live snapshot (CollecTRI)",
                "retrieved": retrieved,
                "validated": True,
                "status": status,
                "sha256": digest,
                "bytes": size,
                "n_edges": int(v_edges),
                "n_tfs": int(v_tfs),
                "n_targets": int(v_targets),
                "last_error": None,
            })
            result.update({
                "validated": True,
                "status": status,
                "sha256": digest,
                "bytes": size,
                "n_edges": int(v_edges),
                "n_tfs": int(v_tfs),
                "n_targets": int(v_targets),
                "release": entry["release"],
                "license": dataset.get("license"),
                "license_url": dataset.get("license_url"),
            })
        except Exception as exc:  # noqa: BLE001 - report unverified instead of crashing the workflow
            all_ok = False
            message = f"{type(exc).__name__}: {exc}"
            entry.update({
                "file": f"collectri_{organism}.tsv",
                "organism_code": ORGANISMS[organism],
                "url": entry["url"],
                "retrieved": retrieved,
                "validated": bool(dest.is_file() and entry.get("validated", False)),
                "status": "unverified",
                "last_error": message,
            })
            if dest.is_file() and entry.get("sha256"):
                result.update({
                    "validated": entry.get("validated", False),
                    "status": "unverified",
                    "existing_cache_kept": True,
                    "sha256": entry.get("sha256"),
                    "bytes": entry.get("bytes"),
                    "n_edges": entry.get("n_edges"),
                    "n_tfs": entry.get("n_tfs"),
                    "n_targets": entry.get("n_targets"),
                })
            result.update({"validated": bool(result.get("validated", False)),
                           "status": "unverified", "error": message})
        report["organisms"][organism] = result
    version = _lookup_github_version(args.timeout)
    if version:
        dataset["upstream_version"] = version
        report["upstream_version"] = version
    dataset["last_fetch"] = retrieved
    registry["generated"] = retrieved
    _write_registry(registry)
    report["all_validated"] = all_ok and all(item.get("validated") for item in report["organisms"].values())
    report["note"] = ("Networks cached under .cache/advanced_data/ (not committed). "
                      "License: " + str(dataset.get("license")) + "; source: " + str(dataset.get("source_url")))
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
