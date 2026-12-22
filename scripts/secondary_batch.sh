#!/usr/bin/env bash
set -eu
export OMICSFLOW_R_BATCH=secondary
Rscript --vanilla scripts/secondary.R
store="$OMICSFLOW_ROOT/Rarchives"
if [[ ! -f "$store/secondary-plan.csv" ]]; then
    Rscript --vanilla scripts/plan_r_binaries.R
fi
python3 -B scripts/r_archives.py
Rscript --vanilla scripts/install_r_archives.R
export R_LD_LIBRARY_PATH="${OMICSFLOW_R_LD_PATH:?}"
status=0
Rscript --vanilla scripts/install_secondary.R RSirius RcisTarget ggalt ConsensusTME mMCPcounter VISION || status=1
bash scripts/secondary_followup.sh || status=1
exit "$status"
