"""Optional read-only local API (OP 1.5).

A tiny stdlib ``http.server`` bound to loopback only. It never writes to the project and
never runs a pipeline: it just exposes what is already on disk (version, validation report,
stage checkpoints, run manifest) so a local dashboard or a colleague on the same machine can
read the state of a project. Every endpoint answers JSON on ``GET``; anything else is 405.
"""

from __future__ import annotations

import json
import platform
import sys
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlparse

from . import __version__
from .errors import InputError

LOOPBACK_HOSTS = {"127.0.0.1", "localhost", "::1"}
ENDPOINTS = ("/health", "/version", "/validate", "/status", "/manifest")
DEFAULT_PORT = 8765


def _json_bytes(payload: dict) -> bytes:
    return (json.dumps(payload, ensure_ascii=False, indent=2) + "\n").encode("utf-8")


def _route(project_dir: Path, path: str) -> tuple[int, dict]:
    from .project import MANIFEST_NAME, Project, project_status
    from .validation import validate_project

    if path == "/health":
        return 200, {"status": "ok", "service": "omicsflow", "version": __version__}
    if path == "/version":
        return 200, {"omicsflow": __version__, "python": platform.python_version(),
                     "platform": platform.platform(), "api": "omicsflow.api/1"}
    if path == "/validate":
        return 200, validate_project(project_dir).to_dict()
    if path == "/status":
        try:
            Project.load(project_dir)
        except Exception as exc:
            return 404, {"error": f"项目无法加载：{exc}"}
        return 200, {"project": str(project_dir.name), "stages": project_status(project_dir)}
    if path == "/manifest":
        path_on_disk = project_dir / MANIFEST_NAME
        if not path_on_disk.is_file():
            return 404, {"error": "尚未运行（没有 run_manifest.json）"}
        return 200, json.loads(path_on_disk.read_text(encoding="utf-8"))
    return 404, {"error": "not found", "endpoints": list(ENDPOINTS)}


def _make_handler(project_dir: Path):
    class Handler(BaseHTTPRequestHandler):
        server_version = f"omicsflow/{__version__}"

        def _send(self, status: int, payload: dict, *, allow: str | None = None) -> None:
            body = _json_bytes(payload)
            self.send_response(status)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            if allow:
                self.send_header("Allow", allow)
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self) -> None:  # noqa: N802 - http.server naming
            path = urlparse(self.path).path.rstrip("/") or "/"
            try:
                status, payload = _route(project_dir, path)
            except Exception as exc:  # never leak a traceback over HTTP
                status, payload = 500, {"error": f"{type(exc).__name__}: {exc}"}
            self._send(status, payload)

        def _read_only(self) -> None:
            self._send(405, {"error": "只读接口：只支持 GET", "endpoints": list(ENDPOINTS)}, allow="GET")

        do_POST = do_PUT = do_PATCH = do_DELETE = _read_only

        def log_message(self, fmt: str, *args) -> None:  # keep stderr quiet
            return

    return Handler


def make_server(project_dir: str | Path, host: str = "127.0.0.1", port: int = DEFAULT_PORT) -> ThreadingHTTPServer:
    """Build (but do not start) the read-only server; ``port=0`` picks a free port."""
    if host not in LOOPBACK_HOSTS:
        raise InputError(f"serve 只允许绑定本机回环地址（{', '.join(sorted(LOOPBACK_HOSTS))}），收到 {host!r}",
                         hint="默认 127.0.0.1 即可；本接口是只读的单机接口，不对外开放。")
    project_dir = Path(project_dir)
    if not project_dir.is_dir():
        raise InputError(f"项目目录不存在：{project_dir}", hint="用 --project 指定 omicsflow project init 建出的目录。")
    server = ThreadingHTTPServer((host, int(port)), _make_handler(project_dir.resolve()))
    server.daemon_threads = True
    return server


def cmd_serve(args) -> int:
    server = make_server(args.project, host=args.host, port=args.port)
    host, port = server.server_address[0], server.server_address[1]
    print(f"[omicsflow serve] 只读本地接口：http://{host}:{port}（项目 {Path(args.project).resolve()}）")
    print("                  端点：" + "、".join(ENDPOINTS) + "；按 Ctrl+C 退出")
    sys.stdout.flush()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\n[omicsflow serve] 已停止")
    finally:
        server.server_close()
    return 0