#!/usr/bin/env python3
"""E6 red-team checks: adversarial inputs against the local web API and CLI.

Runs a real uvicorn server in a temporary workspace and probes path traversal,
malformed uploads, cancel semantics, HTML escaping, loopback enforcement and
error hygiene (no tracebacks leaking to users). Writes docs/red_team_result.json.
Exit code 0 only if every probe passes.
"""
from __future__ import annotations

import json
import os
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PY = os.environ.get("OMICSFLOW_REDTEAM_PYTHON") or str(ROOT / ".venv-sc" / "bin" / "python")
if not Path(PY).is_file():
    PY = sys.executable


def free_port() -> int:
    s = socket.socket()
    s.bind(("127.0.0.1", 0))
    p = s.getsockname()[1]
    s.close()
    return p


def http(method: str, url: str, body: bytes | None = None, headers: dict | None = None) -> tuple[int, bytes, dict]:
    req = urllib.request.Request(url, data=body, method=method, headers=headers or {})
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            return resp.status, resp.read(), dict(resp.headers)
    except urllib.error.HTTPError as e:
        return e.code, e.read(), dict(e.headers)


def multipart(files: list[tuple[str, bytes]]) -> tuple[bytes, str]:
    boundary = "----redteam7d3f"
    lines = []
    for name, data in files:
        lines.append(f"--{boundary}\r\nContent-Disposition: form-data; name=\"files\"; filename=\"{name}\"\r\nContent-Type: application/octet-stream\r\n\r\n".encode())
        lines.append(data)
        lines.append(b"\r\n")
    lines.append(f"--{boundary}--\r\n".encode())
    return b"".join(lines), f"multipart/form-data; boundary={boundary}"


def cli(args: list[str], timeout: int = 60) -> tuple[int, str]:
    env = dict(os.environ)
    env["PYTHONPATH"] = str(ROOT)
    p = subprocess.run([PY, "-m", "omicsflow", *args], cwd=str(ROOT), env=env,
                       capture_output=True, text=True, timeout=timeout)
    return p.returncode, (p.stdout + p.stderr)


def main() -> int:
    results: list[dict] = []

    def check(name: str, ok: bool, detail: object) -> None:
        if isinstance(detail, (bytes, bytearray)):
            detail = detail.decode("utf-8", "replace")
        detail = str(detail)
        results.append({"check": name, "pass": bool(ok), "detail": detail[:600]})
        print(("PASS " if ok else "FAIL ") + name + " :: " + detail[:180])

    # ---------- CLI error hygiene ----------
    rc, out = cli(["version", "--json"])
    check("cli.version_json_0_3_0", rc == 0 and '"0.3.0"' in out, out.strip()[:200])

    rc, out = cli(["serve", "--host", "0.0.0.0", "--port", str(free_port())])
    check("cli.serve_rejects_non_loopback", rc != 0 and "127.0.0.1" in out and "Traceback" not in out, out.strip()[:300])

    tmp = Path(tempfile.mkdtemp(prefix="of_redteam_"))
    try:
        obs = tmp / "obs.tsv"
        obs.write_text("sample\tgroup\nS1\tA\nS2\tB\n", encoding="utf-8")
        contr = tmp / "contrasts.yaml"
        contr.write_text("contrasts:\n  - name: B_vs_A\n    reference: A\n    target: B\n", encoding="utf-8")
        empty = tmp / "empty.tsv"
        empty.write_text("", encoding="utf-8")
        rc, out = cli(["differential", "--counts", str(empty), "--observations", str(obs),
                       "--contrasts", str(contr), "--out", str(tmp / "diff_empty")])
        check("cli.differential_empty_counts_graceful", rc != 0 and "Traceback" not in out, f"rc={rc} {out.strip()[:300]}")

        malformed = tmp / "bad.tsv"
        malformed.write_text("gene\tS1\tS2\n\nx\t1\ty\n", encoding="utf-8")
        rc, out = cli(["differential", "--counts", str(malformed), "--observations", str(obs),
                       "--contrasts", str(contr), "--out", str(tmp / "diff_bad")])
        check("cli.differential_malformed_counts_graceful", rc != 0 and "Traceback" not in out, f"rc={rc} {out.strip()[:300]}")

        rc, out = cli(["scrna", "--input", str(tmp / "nope.h5ad"), "--out", str(tmp / "scrna_out")])
        check("cli.scrna_missing_input_graceful", rc != 0 and "Traceback" not in out, f"rc={rc} {out.strip()[:300]}")

        rc, out = cli(["quote", "--samples", "-3", "--analyses", "rnaseq"])
        check("cli.quote_negative_samples_graceful", rc != 0 and "Traceback" not in out, f"rc={rc} {out.strip()[:300]}")

        rc, out = cli(["gate", "--dataset", "no_such_dataset"])
        check("cli.gate_unknown_dataset_graceful", rc != 0 and "Traceback" not in out, f"rc={rc} {out.strip()[:300]}")

        # ---------- Web server ----------
        ws = tmp / "workspace"
        (ws / "runs" / "deadbeef").mkdir(parents=True)
        (ws / "uploads").mkdir(parents=True)
        # A pre-seeded run for plotdata / file traversal / XSS probes.
        delivery = ws / "runs" / "deadbeef" / "delivery"
        (delivery / "05.DimReduction_Clustering").mkdir(parents=True)
        (delivery / "05.DimReduction_Clustering" / "clusters.tsv").write_text(
            "umap_1\tumap_2\tcluster\tcell_type\n0.1\t0.2\t0\tT\n0.3\t0.4\t1\tB\n", encoding="utf-8")
        (delivery / "tables").mkdir()
        (delivery / "tables" / "small.tsv").write_text("a\tb\n1\t2\n", encoding="utf-8")
        (ws / "runs.json").write_text(json.dumps([{
            "id": "deadbeef", "name": "<script>alert(1)</script>", "modality": "scrna",
            "source": "builtin", "status": "succeeded", "created_at": "2026-12-18T00:00:00+00:00",
            "run_dir": str(ws / "runs" / "deadbeef"), "delivery_dir": str(delivery),
            "log_path": str(ws / "runs" / "deadbeef" / "run.log"), "delivery_created": True,
        }]), encoding="utf-8")

        port = free_port()
        base = f"http://127.0.0.1:{port}"
        env = dict(os.environ)
        env["PYTHONPATH"] = str(ROOT)
        srv = subprocess.Popen([PY, "-m", "omicsflow", "serve", "--port", str(port), "--workspace", str(ws)],
                               cwd=str(ROOT), env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        try:
            ready = False
            for _ in range(60):
                try:
                    st, body, _ = http("GET", base + "/api/health")
                    if st == 200:
                        ready = True
                        break
                except Exception:
                    time.sleep(0.25)
            check("web.server_ready", ready, "uvicorn up" if ready else "server did not start")
            if not ready:
                return 1
            data = json.loads(body)
            check("web.health_local_only", data.get("local_only") is True and data.get("version") == "0.3.0", str(data)[:200])

            # Upload traversal filename must be basename-sanitised.
            payload, ctype = multipart([("../../evil.tsv", b"a\tb\n1\t2\n")])
            st, body, _ = http("POST", base + "/api/upload", payload, {"Content-Type": ctype})
            up = json.loads(body)
            check("web.upload_traversal_sanitised", st == 200 and up["files"] == ["evil.tsv"] and not (ws.parent / "evil.tsv").exists(), str(up)[:200])

            # upload_id path traversal rejected.
            st, body, _ = http("POST", base + "/api/detect", json.dumps({"upload_id": "../../.."}).encode(), {"Content-Type": "application/json"})
            check("web.detect_traversal_rejected_400", st == 400, f"{st} {body[:120]}")
            st, body, _ = http("POST", base + "/api/runs", json.dumps({"modality": "rnaseq", "source": "upload", "upload_id": "../../.."}).encode(), {"Content-Type": "application/json"})
            check("web.create_run_traversal_rejected_400", st == 400, f"{st} {body[:120]}")
            st, body, _ = http("POST", base + "/api/runs", json.dumps({"modality": "rnaseq", "source": "weird"}).encode(), {"Content-Type": "application/json"})
            check("web.create_run_unknown_source_400", st == 400, f"{st} {body[:120]}")
            st, body, _ = http("GET", base + "/api/runs/00000000")
            check("web.unknown_run_404", st == 404, f"{st}")
            st, body, _ = http("POST", base + "/api/runs/deadbeef/cancel")
            check("web.cancel_finished_is_noop", st == 200 and json.loads(body).get("ok") is False, body[:120])

            # Path traversal on file/table endpoints.
            st, _, _ = http("GET", base + "/api/runs/deadbeef/file/..%2f..%2f..%2fetc%2fpasswd")
            check("web.file_traversal_404", st == 404, f"{st}")
            st, _, _ = http("GET", base + "/api/runs/deadbeef/tables/..%2f..%2f..%2fetc%2fpasswd")
            check("web.table_traversal_404", st == 404, f"{st}")
            st, body, _ = http("GET", base + "/api/runs/deadbeef/tables/tables/small.tsv")
            check("web.table_preview_ok", st == 200 and json.loads(body).get("header") == ["a", "b"], body[:120])

            # XSS: malicious run name must be escaped in plotdata.html.
            st, body, _ = http("GET", base + "/api/runs/deadbeef/plotdata.html")
            text = body.decode("utf-8", "replace")
            check("web.plotdata_html_escapes_title", st == 200 and "<script>alert(1)</script>" not in text and "&lt;script&gt;" in text, f"len={len(text)}")

            # Cancel a queued run: wrapper sleeps, so second job stays queued.
            wrapper = tmp / "slow_python.sh"
            wrapper.write_text("#!/bin/sh\nsleep 3\nexit 0\n", encoding="utf-8")
            wrapper.chmod(0o755)
            # restart server with wrapper python so every queued job runs a 3s sleep
            srv.terminate()
            try:
                srv.wait(timeout=5)
            except Exception:
                srv.kill()
            env2 = dict(env)
            env2["OMICSFLOW_WEB_PYTHON"] = str(wrapper)
            port2 = free_port()
            base2 = f"http://127.0.0.1:{port2}"
            srv = subprocess.Popen([PY, "-m", "omicsflow", "serve", "--port", str(port2), "--workspace", str(ws)],
                                   cwd=str(ROOT), env=env2, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            for _ in range(60):
                try:
                    if http("GET", base2 + "/api/health")[0] == 200:
                        break
                except Exception:
                    time.sleep(0.25)
            st, b1, _ = http("POST", base2 + "/api/runs", json.dumps({"name": "q1", "modality": "rnaseq", "source": "builtin"}).encode(), {"Content-Type": "application/json"})
            j1 = json.loads(b1)
            st, b2, _ = http("POST", base2 + "/api/runs", json.dumps({"name": "q2", "modality": "rnaseq", "source": "builtin"}).encode(), {"Content-Type": "application/json"})
            j2 = json.loads(b2)
            stc, bc, _ = http("POST", base2 + f"/api/runs/{j2['id']}/cancel")
            time.sleep(1.0)
            st2, bj2, _ = http("GET", base2 + f"/api/runs/{j2['id']}")
            j2after = json.loads(bj2)
            time.sleep(3.5)
            st3, bj2b, _ = http("GET", base2 + f"/api/runs/{j2['id']}")
            j2final = json.loads(bj2b)
            check("web.cancel_queued_stays_cancelled",
                  stc == 200 and json.loads(bc).get("ok") is True and j2after.get("status") == "cancelled" and j2final.get("status") == "cancelled",
                  f"cancel={bc[:80]} after={j2after.get('status')} final={j2final.get('status')}")
            # q1 was already running (or finished after 3s); start a fresh slow run to test running-cancel
            st5, b5, _ = http("POST", base2 + "/api/runs", json.dumps({"name": "r1", "modality": "rnaseq", "source": "builtin"}).encode(), {"Content-Type": "application/json"})
            j5 = json.loads(b5)
            for _ in range(40):
                stg, bg, _ = http("GET", base2 + f"/api/runs/{j5['id']}")
                if json.loads(bg).get("status") == "running":
                    break
                time.sleep(0.1)
            stc5, bc5, _ = http("POST", base2 + f"/api/runs/{j5['id']}/cancel")
            time.sleep(1.2)
            stf, bf, _ = http("GET", base2 + f"/api/runs/{j5['id']}")
            jf = json.loads(bf)
            persisted = json.loads((ws / "runs.json").read_text(encoding="utf-8"))
            pj = next((r for r in persisted if r.get("id") == j5["id"]), {})
            check("web.cancel_running_final_cancelled_persisted",
                  stc5 == 200 and json.loads(bc5).get("ok") is True and jf.get("status") == "cancelled"
                  and jf.get("cancel_requested") is True and jf.get("error") == "用户中止运行"
                  and pj.get("status") == "cancelled" and pj.get("cancel_requested") is True,
                  f"status={jf.get('status')} req={jf.get('cancel_requested')} err={jf.get('error')} disk={pj.get('status')}")

            # empty file list returns clean 400 instead of 422 Field required
            st_e, body_e, _ = http("POST", base2 + "/api/upload", b"--x--\r\n--x--\r\n", {"Content-Type": "multipart/form-data; boundary=x"})
            check("web.empty_upload_400", st_e == 400 and "未选择文件" in body_e.decode("utf-8", "replace"), f"{st_e} {body_e[:120]}")
        finally:
            srv.terminate()
            try:
                srv.wait(timeout=5)
            except Exception:
                srv.kill()
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    passed = sum(1 for r in results if r["pass"])
    summary = {"total": len(results), "passed": passed, "failed": len(results) - passed,
               "all_pass": passed == len(results), "results": results}
    out = ROOT / "docs" / "red_team_result.json"
    out.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"red_team_checks: {passed}/{len(results)} passed -> {out.relative_to(ROOT)}")
    return 0 if summary["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())