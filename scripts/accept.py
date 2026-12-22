"""P1 acceptance entry point, derived from standards/templates/accept.py.

Only complete checks with evidence can pass. An unwired requirement stays red.
"""
import argparse
import datetime
import json
from pathlib import Path
import subprocess
import sys
import shlex

ROOT = Path(__file__).resolve().parents[1]
REQUIRED = [f'O{i}' for i in range(1,17)] + ['O9a'] + [
    'G-'+name for name in 'RUN TEST SOAK RED BLIND AES IDENT BORROW STRANGER SEC TRACE DOC RESEARCH'.split()]
CHECKS = {
    'O12': (['make','doctor'], False, '.cache/doctor.json'),
}
PENDING = {
    'G-BORROW': '旧版 full 只查数量与接入。尚需 P1 各能力块采用证据和 P-15 核对',
    'O1': '尚无六模态实测账本与独立冻结记录',
    'O9a': '六段说明与真实交付树逐文件核对尚未完成',
    'G-RESEARCH': '须有独立审阅及 crosscheck 核验记录，见 docs/research/QUOTE_AUDIT.json',
    'G-TEST': '未取得 P1 连续三轮测试与覆盖率记录',
    'G-RUN': '未取得 P1 两轮全新克隆验证',
}


def now():
    return datetime.datetime.now().astimezone().isoformat(timespec='seconds')


def run(gate, quick):
    cmd, fast, proof = CHECKS.get(gate, ([], False, ''))
    start = now()
    code = None
    summary = PENDING.get(gate,'NOT-RUN，尚未接入完整验收')
    if cmd and quick and not fast:
        summary = 'NOT-RUN，快速恢复未执行长任务'
    elif cmd:
        try:
            p = subprocess.run(cmd, cwd=ROOT, text=True, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, timeout=7200)
            code = p.returncode
            summary = ' '.join(p.stdout.splitlines()[-3:])[:320].replace(str(ROOT), '.')
            if gate == 'O12':
                counters = [line for line in p.stdout.splitlines() if line.startswith(('R dependencies ', 'Tool probes '))]
                if counters:
                    summary = ' · '.join(counters)
                else:
                    code = 1
            if not (ROOT/proof).is_file():
                code, summary = 1, '缺少证据 '+proof
        except (OSError, subprocess.TimeoutExpired) as e:
            code, summary = 1, str(e)
    return dict(id=gate, status='PASS' if code == 0 else 'FAIL', cmd=shlex.join(cmd),
                exit=code, summary=summary, started=start, ended=now(), evidence=proof or None)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--quick', action='store_true')
    quick = parser.parse_args().quick
    commit = subprocess.check_output(['git','rev-parse','HEAD'], cwd=ROOT, text=True).strip()
    rows = [run(g,quick) for g in REQUIRED]
    doc = dict(standard='P1_omicsflow v1.0',commit=commit,date=now(),quick=quick,gates=rows)
    (ROOT/'accept.json').write_text(json.dumps(doc,ensure_ascii=False,indent=2)+'\n')
    failed = sum(g['status'] != 'PASS' for g in rows)
    title = f"{'FAIL' if failed else 'PASS'} · {failed}/{len(rows)} 项未通过"
    lines = ['# OmicsFlow · '+title, '', f"{doc['date']} · {commit[:10]} · "+('快速检查' if quick else '全量入口'),
             '', '| 闸门 | 状态 | 证据或缺口 |','|---|---|---|']
    for g in rows:
        summary = g['summary'].replace('|',' / ')
        lines.append(f"| {g['id']} | {g['status']} | {summary} |")
    lines += ['', '作者事项见 [AUTHOR_FACTS.md](AUTHOR_FACTS.md)。']
    lines.extend(f'- [{p.name}]({p.name})' for p in sorted(ROOT.glob('BLOCKED_*.md'))
                 if '已解决' not in p.read_text().split('\n',1)[0])
    (ROOT/'ACCEPT_REPORT.md').write_text('\n'.join(lines)+'\n')
    print(title)
    return int(bool(failed))


if __name__ == '__main__':
    sys.exit(main())
