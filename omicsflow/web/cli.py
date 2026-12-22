"""CLI entry for ``omicsflow serve`` (local Web workbench; ``--legacy`` keeps old read-only API)."""
from __future__ import annotations

from pathlib import Path

from ..errors import InputError
from ..serve import LOOPBACK_HOSTS, DEFAULT_PORT


def cmd_serve(args) -> int:
    if getattr(args, "legacy", False):
        from ..serve import cmd_serve as legacy_serve
        return legacy_serve(args)
    host = getattr(args, "host", "127.0.0.1") or "127.0.0.1"
    if host not in LOOPBACK_HOSTS:
        raise InputError(
            f"serve 只允许绑定本机回环地址（{', '.join(sorted(LOOPBACK_HOSTS))}），收到 {host!r}",
            hint="默认 127.0.0.1 即可；工作台数据只留在本机，不对外开放。")
    import uvicorn
    from .app import create_app
    repo_root = Path(__file__).resolve().parents[2]
    workspace = getattr(args, "workspace", None)
    app = create_app(workspace=workspace, repo_root=repo_root)
    port = int(getattr(args, "port", DEFAULT_PORT) or DEFAULT_PORT)
    print(f"[omicsflow serve] 本机工作台：http://{host}:{port}（数据留在本机 127.0.0.1；Ctrl+C 退出）", flush=True)
    uvicorn.run(app, host=host, port=port, log_level="warning")
    return 0
