#!/usr/bin/env python3
"""Pre-commit gate: refuse a commit that would leak local paths, addresses or secrets.

Checks every file git is about to commit (staged if anything is staged, otherwise tracked):

1. no absolute macOS home paths (the user home directory prefix) - public files must use relative paths;
2. no e-mail addresses, except the two noreply forms the project itself uses
   (``*@users.noreply.github.com`` and ``*@*.invalid``);
3. no obvious credentials (GitHub PATs, AWS keys, private key blocks, ``token = "..."``);
4. no file larger than 2 MB.

Exit status 0 means "clean". The patterns are assembled from fragments so that this script
does not flag itself.
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

MAX_BYTES = 2 * 1024 * 1024

HOME_PATH = re.compile("/" + "Users" + "/" + r"[A-Za-z0-9._-]+")
EMAIL = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
EMAIL_ALLOWED = re.compile(r"@(users\.noreply\.github\.com|[A-Za-z0-9.-]+\.invalid)$")
SECRETS = {
    "GitHub token": re.compile(r"\b(ghp|gho|ghu|ghs|ghr)_[A-Za-z0-9]{20,}"),
    "GitHub fine-grained token": re.compile(r"\bgithub_pat_[A-Za-z0-9_]{20,}"),
    "AWS access key": re.compile(r"\bAKIA[0-9A-Z]{16}\b"),
    "private key block": re.compile(r"-----BEGIN [A-Z ]*PRIVATE KEY-----"),
    "slack token": re.compile(r"\bxox[baprs]-[A-Za-z0-9-]{10,}"),
    "assigned secret": re.compile(
        r"(?i)\b(api[_-]?key|secret|token|password|passwd)\b\s*[:=]\s*['\"][A-Za-z0-9_\-]{12,}['\"]"
    ),
}

SKIP_SUFFIXES = {".png", ".jpg", ".jpeg", ".gif", ".pdf", ".zip", ".gz", ".ico", ".woff", ".woff2"}


def git(*args: str) -> str:
    return subprocess.run(["git", *args], check=True, capture_output=True, text=True).stdout


def files_to_check() -> list[str]:
    staged = git("diff", "--cached", "--name-only", "--diff-filter=ACMR").split()
    if staged:
        return sorted(set(staged))
    return sorted(set(git("ls-files").split()))


def main() -> int:
    problems: list[str] = []
    for name in files_to_check():
        path = Path(name)
        if not path.is_file():
            continue  # deleted in the index
        size = path.stat().st_size
        if size > MAX_BYTES:
            problems.append(f"{name}: {size} bytes > 2 MB")
        if path.suffix.lower() in SKIP_SUFFIXES:
            continue
        try:
            text = path.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue  # binary file, nothing to scan
        for lineno, line in enumerate(text.splitlines(), 1):
            where = f"{name}:{lineno}"
            if HOME_PATH.search(line):
                problems.append(f"{where}: absolute home path")
            for match in EMAIL.finditer(line):
                if not EMAIL_ALLOWED.search(match.group(0)):
                    problems.append(f"{where}: e-mail address {match.group(0)}")
            for label, pattern in SECRETS.items():
                if pattern.search(line):
                    problems.append(f"{where}: possible {label}")

    if problems:
        print(f"precommit_check: {len(problems)} problem(s) found")
        for problem in problems:
            print(f"  {problem}")
        return 1
    print("precommit_check: ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())
