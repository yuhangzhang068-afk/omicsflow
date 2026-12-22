"""Environment snapshot: versions, platform and CPU, written into run manifests.

Used by ``run_manifest.json`` (step 1.1), by ``omicsflow env`` (step 1.2) and by the local
read-only API (step 1.5). Everything here is a pure read of the running machine; nothing is
installed or modified.
"""

from __future__ import annotations

import functools
import importlib.metadata
import json
import os
import os
import platform
import shutil
import subprocess
import sys

from . import __version__

# The packages OmicsFlow imports directly (kept in sync with pyproject.toml dependencies).
TRACKED_PACKAGES = (
    "pydantic",
    "pydeseq2",
    "gseapy",
    "jinja2",
    "matplotlib",
    "adjustText",
    "seaborn",
    "formulaic",
    "pyyaml",
    "pandas",
    "numpy",
    "scipy",
    "scikit-learn",
)


def _dist_version(name: str) -> str | None:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return None


@functools.lru_cache(maxsize=1)
def r_version() -> str | None:
    """Version of the R found on PATH (``None`` when R is not installed)."""
    rscript = shutil.which("Rscript")
    if rscript is None:
        for candidate in ("/usr/local/bin/Rscript", "/usr/bin/Rscript"):
            if os.access(candidate, os.X_OK):
                rscript = candidate
                break
    if rscript is None:
        return None
    try:
        out = subprocess.run([rscript, "-e", "cat(as.character(getRversion()))"],
                             capture_output=True, text=True, timeout=30, check=False)
    except (OSError, subprocess.SubprocessError):
        return None
    text = out.stdout.strip()
    return text or None


def environment_info() -> dict:
    """A JSON-serialisable snapshot of the runtime environment."""
    return {
        "omicsflow": __version__,
        "python": platform.python_version(),
        "python_implementation": platform.python_implementation(),
        "platform": platform.platform(),
        "system": platform.system(),
        "machine": platform.machine(),
        "cpu_count": os.cpu_count(),
        "executable": os.path.basename(sys.executable),
        "r": r_version(),
        "packages": {name: _dist_version(name) for name in TRACKED_PACKAGES},
    }


def format_environment(info: dict | None = None) -> str:
    info = info or environment_info()
    return json.dumps(info, ensure_ascii=False, indent=2)


def cmd_env(args) -> int:
    """``omicsflow env``: print the environment snapshot as JSON."""
    print(format_environment())
    return 0


def cmd_version(args) -> int:
    """``omicsflow version [--json]``: the single source of the version number (OP 1.5)."""
    info = {"omicsflow": __version__, "python": platform.python_version(),
            "platform": platform.platform(), "api": "omicsflow.api/1"}
    if getattr(args, "json", False):
        print(json.dumps(info, ensure_ascii=False))
    else:
        print(f"omicsflow {info['omicsflow']}（Python {info['python']}，{info['platform']}）")
    return 0
