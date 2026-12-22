"""统一实体 ID（跨产品契约：BioDataGuard / OmicsFlow / crosscheck / Provenio）。

规则只从已有字段派生，不要求重写历史交付包；新交付包可直接由现有清单推导。
- project:  project:<slug>（run_manifest.project / delivery.name）
- dataset:  dataset:<registry-id>（datasets/gate_registry.json 的 id；客户演练为 client_*）
- run:      run:<project>:<started-utc>:<content-hash8>（content hash 取输入文件 sha256 排序后拼接）
- figure:   fig:<owner>:<manifest-id>（owner=dataset id 或交付包名）
- claim:    claim:<owner>:<Cxxx>（claims.json 的 id，如 C001）
"""
from __future__ import annotations

import hashlib
import re
from typing import Iterable

_SLUG = re.compile(r"[^a-zA-Z0-9._-]+")


def slug(text: str) -> str:
    value = _SLUG.sub("-", str(text).strip()).strip("-").lower()
    return value or "unnamed"


def project_id(name: str) -> str:
    return f"project:{slug(name)}"


def dataset_id(registry_id: str) -> str:
    return f"dataset:{slug(registry_id)}"


def run_id(project: str, started_utc: str, input_hashes: Iterable[str]) -> str:
    """Deterministic run ID; ``started_utc`` like ``2026-12-18T01:02:03Z``."""
    stamp = re.sub(r"[^0-9TZ:-]", "", started_utc.strip())
    digest = hashlib.sha256("\n".join(sorted(str(h) for h in input_hashes)).encode()).hexdigest()[:8]
    return f"run:{slug(project)}:{stamp}:{digest}"


def figure_id(owner: str, manifest_id: str) -> str:
    return f"fig:{slug(owner)}:{manifest_id}"


def claim_id(owner: str, raw_claim_id: str) -> str:
    raw = str(raw_claim_id).strip()
    if not raw.upper().startswith("C"):
        raw = f"C{int(raw):03d}" if raw.isdigit() else raw
    return f"claim:{slug(owner)}:{raw}"
