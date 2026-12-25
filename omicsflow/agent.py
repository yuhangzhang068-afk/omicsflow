"""``omicsflow agent``: plan the design, run the standard pipeline, hand custom work to a coding
agent, audit the result.

* ``plan``   design review (:mod:`omicsflow.agent_design`); writes ``design_card.json/.md``.
* ``run``    refuses a ``BLOCK`` design (unless each blocking code is named in ``--accept-risk``),
             applies the recommended option of an ``ADJUST`` design, then calls ``deliver``.
* ``custom`` ``init`` writes a task file for a coding agent (Codex / Claude Code, run by the
             user); ``run`` executes the script it produced inside ``9.Custom/`` only and records
             the script hash; any change to the rest of the package is reported as a failure.
* ``audit``  post-analysis recheck (:mod:`omicsflow.agent_audit`).

Exit codes: 0 pass, 1 an audit or custom-step check failed, 3 design blocked.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path

from .agent_audit import REPO_ROOT, audit_package
from .agent_design import format_card, plan_design, write_card
from .errors import InputError

BLOCKED_EXIT = 3
CUSTOM_DIR = "9.Custom"
CUSTOM_TIMEOUT = 1800


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _git_head() -> str:
    return subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True).stdout.strip()


def cmd_agent(args) -> int:
    action = getattr(args, "agent_command", None)
    if action == "plan":
        return _plan(args)
    if action == "run":
        return _run(args)
    if action == "custom":
        return _custom(args)
    if action == "audit":
        return _audit(args)
    raise InputError("用法：omicsflow agent {plan,run,custom,audit}")


def _plan(args) -> int:
    card = plan_design(args.metadata, group_column=args.group_column, sample_column=args.sample_column,
                       reference=args.reference, target=args.target, batch_column=args.batch_column,
                       subject_column=args.subject_column, matrix=args.matrix, question=args.question)
    card["deliver"] = {"organism": args.organism, "alpha": args.alpha}
    path = write_card(card, args.out)
    print(format_card(card))
    print(f"设计卡已写入 {path}")
    return BLOCKED_EXIT if card["verdict"] == "BLOCK" else 0


def _run(args) -> int:
    card_path = Path(args.card)
    card = json.loads(card_path.read_text(encoding="utf-8"))
    blocking = [f["code"] for f in card["findings"] if f["level"] == "BLOCK"]
    accepted = set(args.accept_risk or [])
    unaccepted = [c for c in blocking if c not in accepted]
    if unaccepted:
        print(f"[omicsflow agent] 设计被拦截：{', '.join(unaccepted)}。\n"
              f"原因见 {card_path.with_name('design_card.md')}。如果确认要在此设计下继续，"
              f"逐个写出代码：--accept-risk {' --accept-risk '.join(unaccepted)}（会写进运行记录和报告）。",
              file=sys.stderr)
        return BLOCKED_EXIT
    batch = card.get("batch_column") or (card.get("recommended") or {}).get("batch_column")
    inputs = card["inputs"]
    argv = ["deliver", "--out", str(args.out), "--metadata", inputs["metadata"],
            "--group-column", card["group_column"], "--reference", card["reference"],
            "--organism", card.get("deliver", {}).get("organism", "mouse"),
            "--alpha", str(card.get("deliver", {}).get("alpha", 0.1))]
    if inputs.get("matrix"):
        argv += ["--matrix", inputs["matrix"]]
    if len(card["targets"]) == 1:
        argv += ["--target", card["targets"][0]]
    if batch:
        argv += ["--batch-column", batch]
    argv += list(args.deliver_args or [])
    from .cli import main as cli_main
    started = time.time()
    code = cli_main(argv)
    package = Path(args.out)
    if code == 0 and package.is_dir():
        out = package / "0.SupFile" / "agent"
        out.mkdir(parents=True, exist_ok=True)
        write_card(card, out)
        (out / "run_record.json").write_text(json.dumps({
            "schema": "omicsflow.agent_run/1", "argv": ["python", "-m", "omicsflow", *argv],
            "design_verdict": card["verdict"], "applied_batch_column": batch,
            "accepted_risks": sorted(accepted), "accepted_findings": [f for f in card["findings"] if f["code"] in accepted],
            "git_commit": _git_head(), "seconds": round(time.time() - started, 1),
        }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return code


def _snapshot(package: Path) -> dict[str, str]:
    out = {}
    for path in sorted(package.rglob("*")):
        if not path.is_file():
            continue
        rel = path.relative_to(package).as_posix()
        if rel.startswith(f"{CUSTOM_DIR}/") or rel.startswith("0.SupFile/agent/"):
            continue
        out[rel] = _sha256(path)
    return out


def _custom(args) -> int:
    package = Path(args.package).resolve()
    if not (package / "delivery.json").is_file():
        raise InputError(f"{package} 不是 OmicsFlow 交付包（缺少 delivery.json）")
    work = package / CUSTOM_DIR
    work.mkdir(exist_ok=True)
    if args.custom_action == "init":
        task = [f"# 个性化分析任务", "", f"需求：{args.task}", "",
                "## 给编码 Agent 的约定", "",
                f"- 交付包：`{package}`（只读）。读取 `4.Differential/`、`0.SupFile/inputs/`。",
                f"- 只允许写入 `{work}`；脚本接收 `--package` 与 `--out` 两个参数。",
                "- 不联网、不安装包、不改包内其他文件；改了会被判失败。",
                "- 每个数字写进结果表，脚本打印它回答了什么。",
                "- 写完后由用户运行：`python -m omicsflow agent custom run --package <包> --script <脚本>`。", ""]
        (work / "TASK.md").write_text("\n".join(task), encoding="utf-8")
        print(f"任务单：{work / 'TASK.md'}")
        return 0
    script = Path(args.script).resolve()
    if not script.is_file():
        raise InputError(f"找不到脚本 {script}")
    before = _snapshot(package)
    started = time.time()
    result = subprocess.run([sys.executable, "-I", str(script), "--package", str(package), "--out", str(work)],
                            capture_output=True, text=True, timeout=CUSTOM_TIMEOUT)
    after = _snapshot(package)
    changed = sorted({k for k in before if before.get(k) != after.get(k)} | (set(after) - set(before)))
    produced = sorted(p.relative_to(package).as_posix() for p in work.rglob("*") if p.is_file() and p.name != "custom_run.json")
    record = {"schema": "omicsflow.custom_run/1", "script": str(script), "script_sha256": _sha256(script),
              "exit_code": result.returncode, "changed_outside_custom": changed, "produced": produced,
              "stdout_tail": result.stdout[-1500:], "stderr_tail": result.stderr[-800:],
              "seconds": round(time.time() - started, 1), "git_commit": _git_head()}
    (work / "custom_run.json").write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    ok = result.returncode == 0 and not changed and bool(produced)
    print(("通过" if ok else "失败") + f"：脚本退出码 {result.returncode}，包内其他文件改动 {len(changed)} 个，产出 {len(produced)} 个")
    for name in changed[:5]:
        print(f"  被改动：{name}")
    return 0 if ok else 1


def _audit(args) -> int:
    result = audit_package(args.package, provenio=args.provenio, use_crosscheck=not args.no_crosscheck)
    mark = {"PASS": "通过", "FAIL": "不一致", "SKIP": "未执行"}
    for c in result["checks"]:
        print(f"[{mark[c['status']]}] {c['id']}：{c['detail']}")
    print(f"回查结论：{result['verdict']}（通过 {result['n_pass']}，不一致 {result['n_fail']}，未执行 {result['n_skip']}）")
    return 0 if result["verdict"] == "PASS" else 1
