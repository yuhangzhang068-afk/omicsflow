#!/usr/bin/env python3
"""Long-running local Web soak test (default 32 min) for E6.

Starts `omicsflow serve` on a loopback port, polls read-only API endpoints, records
the server RSS every 30 s, and writes docs/STRESS_TEST.md. No customer data; uses
only local public/demo routes. Set --minutes 32 --interval 10.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "STRESS_TEST.md"


def rss_mb(pid: int) -> float | None:
    try:
        out = subprocess.run(["ps", "-o", "rss=", "-p", str(pid)], capture_output=True, text=True).stdout.strip()
        return round(int(out.split()[0]) / 1024.0, 2) if out else None
    except Exception:
        return None


def get(url: str, timeout: float = 10.0) -> tuple[int, int, float]:
    t0 = time.time()
    try:
        with urllib.request.urlopen(url, timeout=timeout) as resp:
            body = resp.read()
            return resp.status, len(body), round(time.time() - t0, 3)
    except Exception:
        return 0, 0, round(time.time() - t0, 3)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--minutes", type=float, default=32.0)
    ap.add_argument("--interval", type=float, default=10.0)
    ap.add_argument("--port", type=int, default=8795)
    ap.add_argument("--workspace", default=str(ROOT / ".cache/stress_ws"))
    args = ap.parse_args()

    ws = Path(args.workspace)
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    log = ws / "server.log"
    cmd = [".venv-sc/bin/python", "-m", "omicsflow", "serve", "--host", "127.0.0.1",
           "--port", str(args.port), "--workspace", str(ws)]
    env = dict(os.environ, PYTHONPATH=str(ROOT))
    with log.open("w") as fh:
        proc = subprocess.Popen(cmd, cwd=str(ROOT), env=env, stdout=fh, stderr=subprocess.STDOUT)
    base = f"http://127.0.0.1:{args.port}"
    try:
        for _ in range(60):
            st, _, _ = get(base + "/api/health", timeout=2)
            if st == 200:
                break
            time.sleep(1)
        else:
            raise RuntimeError("server did not become healthy; see " + str(log))

        urls = ["/api/health", "/api/meta", "/api/projects", "/api/compat", "/api/settings", "/"]
        samples = []
        requests = 0
        errors = 0
        t_start = time.time()
        next_rss = t_start
        while time.time() - t_start < args.minutes * 60:
            for u in urls:
                st, n, sec = get(base + u)
                requests += 1
                if st != 200:
                    errors += 1
            now = time.time()
            if now >= next_rss:
                samples.append({"t": round(now - t_start, 1), "rss_mb": rss_mb(proc.pid)})
                next_rss = now + 30
            time.sleep(args.interval)
        elapsed = round(time.time() - t_start, 1)
        alive = proc.poll() is None
        mem = [s["rss_mb"] for s in samples if s["rss_mb"] is not None]
        first = sum(mem[:4]) / len(mem[:4]) if mem else 0
        last = sum(mem[-4:]) / len(mem[-4:]) if mem else 0
        growth = round(last - first, 2)
        growth_pct = round(100 * growth / first, 2) if first else None
        ok = alive and errors == 0 and (growth_pct is None or growth_pct < 15.0)
        lines = [
            "# Web 压力测试记录（≥30 分钟 soak，T8 E6）", "",
            f"- 日期：{time.strftime('%Y-%m-%d')}",
            f"- 命令：`python3 scripts/stress_web.py --minutes {args.minutes} --interval {args.interval}`",
            f"- 服务：`omicsflow serve --host 127.0.0.1 --port {args.port} --workspace .cache/stress_ws`",
            f"- 时长：{elapsed} s（{args.minutes} min）；请求轮次 {requests} 次（每轮 {len(urls)} 个只读端点）；HTTP 错误 {errors}",
            f"- 采样点：{len(samples)}；RSS 首段均值 {first:.2f} MiB → 末段均值 {last:.2f} MiB；增长 {growth} MiB（{growth_pct}%）",
            f"- 服务存活：{'是' if alive else '否'}；结论：**{'通过' if ok else '未通过'}**", "",
            "## 采样（前 5 / 后 5）", "",
            "```json",
            json.dumps(samples[:5] + (["..."] if len(samples) > 10 else []) + samples[-5:], ensure_ascii=False),
            "```", "",
            "判据：服务不退出、HTTP 0 错误、RSS 首末段增长 <15%。",
        ]
        OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
        print(f"soak ok={ok} elapsed={elapsed}s req={requests} err={errors} rss {first}->{last} MiB ({growth_pct}%)")
        return 0 if ok else 1
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=10)
        except Exception:
            proc.kill()


if __name__ == "__main__":
    raise SystemExit(main())
