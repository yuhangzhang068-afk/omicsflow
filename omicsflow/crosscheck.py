"""Optional crosscheck integration (agent-crosscheck, MIT, pure standard library).

OmicsFlow never imports crosscheck: it runs ``python -m crosscheck`` as a subprocess with
``PYTHONPATH`` pointing at the checkout, so the pipeline behaves exactly the same when crosscheck
is not installed. Detection order: an explicit path, the environment variable ``CROSSCHECK_DIR``,
then ``.cache/vendor/agent-crosscheck`` under the current directory and under the repository root.

Nothing in this module changes the delivery package except for the files it writes:
``0.SupFile/crosscheck_pack/verify_report.json`` and ``heuristic_report.json`` (crosscheck's own
output) plus ``0.SupFile/crosscheck_run.json`` (our record of whether the step ran, with the tool
version and commit).
"""

from __future__ import annotations
from .errors import OmicsFlowError, Severity

import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

VENDOR_RELATIVE = Path(".cache") / "vendor" / "agent-crosscheck"
RUN_RECORD = "crosscheck_run.json"
PACK_RELATIVE = "0.SupFile/crosscheck_pack"
TIMEOUT = 300


class CrosscheckError(OmicsFlowError, RuntimeError):
    """Raised when crosscheck is present but cannot be run."""

    code = "E_CROSSCHECK"
    severity = Severity.RECOVERABLE
    hint = "确认 .cache/vendor/agent-crosscheck 或 CROSSCHECK_DIR 指向可运行的 crosscheck"


def find_crosscheck(explicit: str | Path | None = None) -> Path | None:
    """Return the checkout that holds the ``crosscheck`` package, or ``None``."""
    candidates: list[Path] = []
    if explicit:
        candidates.append(Path(explicit))
    if os.environ.get("CROSSCHECK_DIR"):
        candidates.append(Path(os.environ["CROSSCHECK_DIR"]))
    candidates.append(Path.cwd() / VENDOR_RELATIVE)
    candidates.append(Path(__file__).resolve().parent.parent / VENDOR_RELATIVE)
    for candidate in candidates:
        if (candidate / "crosscheck" / "__main__.py").is_file():
            return candidate.resolve()
    return None


def tool_version(root: str | Path) -> dict:
    """Version from ``crosscheck/__init__.py`` and the commit from git, without importing it."""
    root = Path(root)
    version = "未知"
    init = root / "crosscheck" / "__init__.py"
    if init.is_file():
        match = re.search(r"__version__\s*=\s*[\"']([^\"']+)[\"']", init.read_text(encoding="utf-8"))
        if match:
            version = match.group(1)
    commit = None
    try:
        result = subprocess.run(["git", "-C", str(root), "rev-parse", "HEAD"],
                                capture_output=True, text=True, timeout=30)
        if result.returncode == 0 and result.stdout.strip():
            commit = result.stdout.strip()
    except (OSError, subprocess.SubprocessError):
        commit = None
    return {"name": "agent-crosscheck", "version": version, "commit": commit}


def _run(root: Path, command: str, pack: Path, out: Path) -> dict:
    # the subprocess runs with cwd=root, so the pack and the report path must be absolute
    pack, out = pack.resolve(), out.resolve()
    env = dict(os.environ)
    env["PYTHONPATH"] = str(root) + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    started = time.time()
    try:
        result = subprocess.run(
            [sys.executable, "-m", "crosscheck", command, str(pack), "--out", str(out)],
            cwd=str(root), env=env, capture_output=True, text=True, timeout=TIMEOUT)
    except (OSError, subprocess.SubprocessError) as exc:
        raise CrosscheckError(f"无法运行 crosscheck {command}：{exc}") from exc
    return {"command": command, "exit_code": result.returncode,
            "seconds": round(time.time() - started, 3),
            "stdout": result.stdout, "stderr": result.stderr, "report": str(out)}


def run(pack: str | Path, root: str | Path, reproducible: bool = False) -> dict:
    """Run ``verify`` and ``heuristic-baseline`` on ``pack`` and return what the report needs.

    ``reproducible=True`` writes ``0.0`` for the ``seconds`` fields.
    """
    pack, root = Path(pack).resolve(), Path(root).resolve()
    verify_out = pack / "verify_report.json"
    heuristic_out = pack / "heuristic_report.json"
    verify = _run(root, "verify", pack, verify_out)
    heuristic = _run(root, "heuristic-baseline", pack, heuristic_out)
    summary = None
    if verify_out.is_file():
        summary = json.loads(verify_out.read_text(encoding="utf-8")).get("summary")
    if summary is None:
        raise CrosscheckError(f"crosscheck verify 没有写出报告（退出码 {verify['exit_code']}）："
                              f"{verify['stderr'].strip() or verify['stdout'].strip()}")
    findings = None
    if heuristic_out.is_file():
        findings = len(json.loads(heuristic_out.read_text(encoding="utf-8")).get("findings", []))
    return {
        "tool": tool_version(root),
        "verify": {"summary": summary, "exit_code": verify["exit_code"],
                   "seconds": 0.0 if reproducible else verify["seconds"]},
        "heuristic": {"findings": findings, "exit_code": heuristic["exit_code"],
                      "seconds": 0.0 if reproducible else heuristic["seconds"]},
    }


def write_run_record(package: str | Path, record: dict, recorded: str | None = None) -> Path:
    """Write ``0.SupFile/crosscheck_run.json``: did the step run, with what, and how it ended.

    ``recorded`` pins the timestamp (reproducible project runs pass the project's ``created``).
    """
    path = Path(package) / "0.SupFile" / RUN_RECORD
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "ran": bool(record.get("ran")),
        "reason": record.get("reason"),
        "pack": PACK_RELATIVE,
        "claims": record.get("claims"),
        "sentences": record.get("sentences"),
        "tool": record.get("tool"),
        "verify": record.get("verify"),
        "heuristic": record.get("heuristic"),
        "recorded": recorded or time.strftime("%Y-%m-%d %H:%M:%S %z"),
    }
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return path
