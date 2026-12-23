"""Comparison direction of the joint analysis (default: T2D relative to Normal)."""

from __future__ import annotations

GROUPS = ("Normal", "T2D")


def target_of(reference: str) -> str:
    if reference not in GROUPS:
        raise ValueError(f"reference must be one of {GROUPS}: {reference!r}")
    return GROUPS[1] if reference == GROUPS[0] else GROUPS[0]


def diff_column(reference: str) -> str:
    return f"mean_diff_{target_of(reference).lower()}_minus_{reference.lower()}"


def label(reference: str) -> str:
    """``T2D − Normal`` style label (U+2212) used in narrative text."""
    return f"{target_of(reference)}−{reference}"
