#!/usr/bin/env bash
# Run after mounting the approved volume. Test with external files only.
set -eu
python3 -B scripts/omics_volume.py python3 -B - <<'PY'
import os, subprocess, sys, tempfile
from pathlib import Path
tmp=Path(os.environ['TMPDIR'])
with tempfile.TemporaryFile(dir=tmp) as f:
    f.write(b'normal write')
target=tmp/'host-guard-probe'
assert not target.exists()
subprocess.run([sys.executable,'-B','-c',"""
import sys
try:
    open(sys.argv[1],'xb').close()
except PermissionError:
    sys.exit(0)
sys.exit(1)
""",str(target)],check=True)
assert not target.exists()
assert 'JAVA_HOME' not in os.environ
print('Child process write restriction verified')
PY
