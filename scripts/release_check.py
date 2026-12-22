#!/usr/bin/env python3
"""Release check (OP 1.5): the version is one number in one place, and everything agrees.

Checks:
1. ``omicsflow/__init__.py`` defines ``__version__`` as ``X.Y.Z`` (semver);
2. ``pyproject.toml`` reads the version dynamically from that attribute and has no static version;
3. ``CHANGELOG.md`` has a ``## [X.Y.Z] - YYYY-MM-DD`` section and it is the newest released version;
4. the installed distribution metadata (if omicsflow is installed) reports the same version.

Exit status 0 means all checks passed. Usage: ``python scripts/release_check.py``.
"""

from __future__ import annotations

import importlib.metadata
import re
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SEMVER = re.compile(r"^\d+\.\d+\.\d+$")
INIT_VERSION = re.compile(r'^__version__\s*=\s*["\']([^"\']+)["\']', re.M)


def read_version(root: Path) -> str:
    match = INIT_VERSION.search((root / "omicsflow" / "__init__.py").read_text(encoding="utf-8"))
    if not match:
        raise SystemExit("release_check: omicsflow/__init__.py 没有 __version__")
    return match.group(1)


def check(root: Path = ROOT) -> list[tuple[bool, str]]:
    results: list[tuple[bool, str]] = []

    version = read_version(root)
    results.append((bool(SEMVER.match(version)), f"__version__ = {version}（语义化版本 X.Y.Z）"))

    data = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))
    project = data.get("project", {})
    dynamic = project.get("dynamic", [])
    attr = data.get("tool", {}).get("setuptools", {}).get("dynamic", {}).get("version", {}).get("attr")
    ok = "version" not in project and "version" in dynamic and attr == "omicsflow.__version__"
    results.append((ok, "pyproject.toml 动态读取 omicsflow.__version__，没有写死的 version"))

    changelog = (root / "CHANGELOG.md").read_text(encoding="utf-8")
    headings = re.findall(r"^## \[([^\]]+)\](?: - (\d{4}-\d{2}-\d{2}))?", changelog, re.M)
    released = [(name, date) for name, date in headings if name not in ("Unreleased",)]
    has_entry = any(name == version and bool(date) for name, date in released)
    results.append((has_entry, f"CHANGELOG.md 有 ## [{version}] - YYYY-MM-DD 条目"))
    newest_ok = bool(released) and released[0][0] == version
    results.append((newest_ok, f"CHANGELOG.md 最新已发布版本是 {version}"
                               + (f"（实际最前：{released[0][0]}）" if released else "")))

    try:
        installed = importlib.metadata.version("omicsflow")
    except importlib.metadata.PackageNotFoundError:
        installed = None
    if installed is None:
        results.append((True, "omicsflow 未安装（跳过安装元数据比对）"))
    else:
        results.append((installed == version,
                        f"安装元数据版本 {installed} 与 __version__ {version} 一致"
                        if installed == version else
                        f"安装元数据版本 {installed} != __version__ {version}（先跑 uv pip install --no-deps -e .）"))
    return results


def main(argv: list[str] | None = None) -> int:
    results = check()
    for ok, message in results:
        print(("ok   " if ok else "FAIL ") + message)
    failed = [m for ok, m in results if not ok]
    if failed:
        print(f"release_check: {len(failed)} 项未通过")
        return 1
    print("release_check: ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())