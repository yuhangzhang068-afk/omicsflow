#!/usr/bin/env bash
# Test both local executors by moving the same string through two independent DAGs.
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
export PATH="${OMICSFLOW_CONTROL:?external control environment required}/bin:$PATH"
nf="$OMICSFLOW_CONTROL/bin/nextflow"
test -x "$nf" && test -x "$OMICSFLOW_CONTROL/bin/snakemake" && test -x "$OMICSFLOW_CONTROL/bin/mamba" || exit 1
mkdir -p "$root/.cache"
work="$(mktemp -d "$root/.cache/workflow.XXXXXXXX")"
cd "$work"
export NXF_OFFLINE=true NXF_DISABLE_CHECK_LATEST=true
"$nf" -version
snakemake --version
mamba --version
cat > main.nf <<'NF'
process emitProbe {
    output:
    path 'message.txt'
    script:
    """
    printf 'OmicsFlow' > message.txt
    """
}
workflow {
    emitProbe().view { it.text }
}
NF
"$nf" run main.nf > nextflow.log
grep -x 'OmicsFlow' nextflow.log
cat > Snakefile <<'SNAKE'
rule probe:
    output: "message.txt"
    shell: "printf OmicsFlow > {output}"
SNAKE
snakemake --cores 1 --quiet
test "$(cat message.txt)" = OmicsFlow
echo "Both workflow probes produced the expected message."
