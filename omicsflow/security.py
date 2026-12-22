"""Offline self-check (OP 5.4): run the pipeline with network access blocked at the Python socket layer.

This is a verification aid, not a sandbox: it blocks socket connections in the child Python process
(and any child Python process that inherits PYTHONPATH). It does not firewall external binaries or
the whole operating system; see docs/OFFLINE_CHECK.md for scope and recorded results.
"""

from __future__ import annotations

from .errors import OmicsFlowError, Severity

import ast
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

BLOCKER = '''"""Block outbound network connections inside this Python process tree (offline self-check)."""
import socket


class NetworkBlocked(RuntimeError):
    pass


def _blocked(*args, **kwargs):
    raise NetworkBlocked("network access blocked by OmicsFlow offline self-check")


socket.socket.connect = _blocked
socket.socket.connect_ex = _blocked
socket.create_connection = _blocked
socket.getaddrinfo = _blocked
'''

NETWORK_MODULES = {"requests", "urllib3", "httpx", "aiohttp", "urllib.request", "http.client", "ftplib"}
# Explicit opt-in fetch command (omicsflow genesets fetch) only; never reached by demo/analysis.
ALLOWED_NETWORK_IMPORTS = {
    ("omicsflow/genesets.py", "urllib.request"),
    ("omicsflow/geo.py", "urllib.request"),
    ("scripts/fetch_extra_genesets.py", "urllib.request"),
    ("scripts/fetch_advanced_data.py", "urllib.request"),
    # developer-only QA tools: loopback HTTP probes against 127.0.0.1 (never imported by runtime)
    ("scripts/red_team_checks.py", "urllib.request"),
    ("scripts/stress_web.py", "urllib.request"),
}


class SecurityCheckError(OmicsFlowError, RuntimeError):
    code = "E_OFFLINE_CHECK"
    severity = Severity.RECOVERABLE
    hint = "查看 offline_check.json 与子进程日志；确认没有新增联网依赖"


def audit_network_imports(source_root: str | Path | None = None) -> dict:
    """Static scan of omicsflow/*.py and scripts/*.py for network-capable imports."""
    root = Path(source_root) if source_root else ROOT
    hits: list[dict] = []
    files = sorted((root / "omicsflow").glob("*.py")) + sorted((root / "scripts").glob("*.py"))
    for path in files:
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"))
        except SyntaxError:
            continue
        for node in ast.walk(tree):
            names: list[str] = []
            if isinstance(node, ast.Import):
                names = [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module]
            for name in names:
                if name in NETWORK_MODULES or name.split(".")[0] in NETWORK_MODULES:
                    hits.append({"file": path.relative_to(root).as_posix(), "import": name,
                                 "line": getattr(node, "lineno", None)})
    unexpected = [h for h in hits if (h["file"], h["import"]) not in ALLOWED_NETWORK_IMPORTS]
    return {"files_scanned": len(files), "network_imports": hits, "unexpected": unexpected,
            "allowlist": ["omicsflow/genesets.py: urllib.request 只用于用户显式执行的 genesets fetch（按需下载 GO BP）",
                          "omicsflow/geo.py: urllib.request 只用于用户显式执行的 `omicsflow geo fetch` / `deliver --geo`（NCBI GEO 公开 FTP）",
                          "scripts/fetch_extra_genesets.py: 用户显式执行的基因集下载脚本（运行时只读缓存）",
                          "scripts/fetch_advanced_data.py: 用户显式执行的 CollecTRI 缓存下载脚本（运行时只读缓存）",
                          "scripts/red_team_checks.py / scripts/stress_web.py: 仅本机 127.0.0.1 QA 探针，运行时不导入"],
            "clean": not unexpected}


def run_offline_check(out_dir: str | Path | None = None, timeout: int = 900) -> dict:
    """Run ``omicsflow demo`` in a subprocess with socket connections blocked."""
    started = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        block_dir = tmp_path / "blocker"
        block_dir.mkdir()
        (block_dir / "sitecustomize.py").write_text(BLOCKER, encoding="utf-8")
        demo_out = tmp_path / "demo"
        env = dict(os.environ)
        env["PYTHONPATH"] = str(block_dir) + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
        env["CROSSCHECK_DIR"] = str(tmp_path / "no-crosscheck")  # optional step must skip cleanly
        command = [sys.executable, "-m", "omicsflow", "demo", "--out", str(demo_out)]
        proc = subprocess.run(command, env=env, capture_output=True, text=True, timeout=timeout)
        blocked = "NetworkBlocked" in (proc.stdout + proc.stderr) or "network access blocked" in (proc.stdout + proc.stderr)
        report_html = demo_out / "6.Report" / "report.html"
        report_en = demo_out / "6.Report" / "report_en.html"
        audit = audit_network_imports()
        result = {
            "schema": "omicsflow.offline_check/1",
            "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
            "seconds": round(time.time() - started, 2),
            "command": "omicsflow demo --out <temp>/demo（PYTHONPATH 注入 sitecustomize 拦截 socket）",
            "returncode": proc.returncode,
            "network_block_triggered": blocked,
            "demo_completed": proc.returncode == 0 and report_html.is_file(),
            "report_html_bytes": report_html.stat().st_size if report_html.is_file() else None,
            "report_en_present": report_en.is_file(),
            "static_audit": audit,
            "status": "PASS" if proc.returncode == 0 and not blocked and report_html.is_file() and audit["clean"] else "FAIL",
            "limitations": [
                "只拦截子进程树里 Python 的 socket.connect/connect_ex/create_connection/getaddrinfo；",
                "不拦截外部二进制（如 Rscript）或操作系统级网络；测试时已确认 demo 未调用网络工具；",
                "不是系统防火墙，不能替代在真实断网机器上复验。",
            ],
            "stdout_tail": proc.stdout[-1500:],
            "stderr_tail": proc.stderr[-1000:],
        }
    if out_dir:
        out = Path(out_dir)
        out.mkdir(parents=True, exist_ok=True)
        (out / "offline_check.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n",
                                                encoding="utf-8")
    return result


def cmd_offline_check(args) -> int:
    result = run_offline_check(getattr(args, "out", None), timeout=getattr(args, "timeout", 900) or 900)
    print(f"[offline-check] 结论：{result['status']}（{result['seconds']} 秒）；demo 完成={result['demo_completed']}；"
          f"触发网络拦截={result['network_block_triggered']}；静态联网导入={len(result['static_audit']['network_imports'])}"
          f"（非白名单 {len(result['static_audit']['unexpected'])}）")
    if args.out:
        print(f"[offline-check] 已写出 {Path(args.out) / 'offline_check.json'}")
    if result["status"] != "PASS":
        raise SecurityCheckError("离线自检未通过；详见 offline_check.json")
    return 0
