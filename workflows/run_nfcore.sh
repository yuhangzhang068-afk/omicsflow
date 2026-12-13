#!/usr/bin/env bash
# Run one nf-core pipeline and record wall time, container/VM memory samples, image footprint
# and Nextflow's own trace/report/timeline/dag files.
#
# usage: run_nfcore.sh <label> [pipeline] [revision] [profiles] [extra nextflow args...]
#   defaults: nf-core/rnaseq 3.28.0 test,docker,arm64
#
# Environment:
#   OMICSFLOW_COLIMA_PROFILE  colima profile to talk to (default: omicsflow)
#   DOCKER_HOST               overrides the colima socket derived from the profile
#   OMICSFLOW_RUNS_DIR        where run directories are created (default: <repo>/runs)
set -u

WS="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
label=${1:?usage: run_nfcore.sh <label> [pipeline] [revision] [profiles] [extra nextflow args...]}
pipeline=${2:-nf-core/rnaseq}
revision=${3:-3.28.0}
profiles=${4:-test,docker,arm64}
if [ $# -gt 4 ]; then shift 4; else shift $#; fi

RUNS_DIR="${OMICSFLOW_RUNS_DIR:-$WS/runs}"
RUN="$RUNS_DIR/$label"
mkdir -p "$RUN/tmp" || exit 2
cd "$RUN" || exit 2
export TMPDIR="$RUN/tmp"                       # keep Nextflow's temp files inside the run directory
export NXF_OPTS="-Xms512m -Xmx4g -XX:-UsePerfData"
export DOCKER_HOST="${DOCKER_HOST:-unix://$HOME/.colima/${OMICSFLOW_COLIMA_PROFILE:-omicsflow}/docker.sock}"
export PATH="$WS/scripts:$PATH"

# Host disk guard: never start a run that may pull images when the host has less than 20 GiB
# free, and record the host free space before and after the run.
host_avail_gib() { df -k "$WS" | tail -1 | awk '{printf "%.1f", $4/1048576}'; }
host_before=$(host_avail_gib)
if [ "${host_before%.*}" -lt 20 ]; then
  echo "host disk free is ${host_before} GiB, below the 20 GiB floor; refusing to start ($label)"
  exit 4
fi
echo "host free before run: ${host_before} GiB"
if [ "${host_before%.*}" -lt 30 ]; then
  echo "WARNING: host disk free is ${host_before} GiB; the 30 GiB line for the period before the external drive arrives is not met"
fi

docker system df > docker_df_before.txt 2>&1
docker images --no-trunc --format '{{.ID}}\t{{.Repository}}\t{{.Tag}}\t{{.Size}}' | sort > images_before.tsv

# Sample container memory every 10 s and whole-VM memory every 30 s.
(
  n=0
  while true; do
    ts=$(date +%s)
    docker stats --no-stream --format "${ts}|container|{{.Name}}|{{.MemUsage}}|{{.CPUPerc}}" 2>/dev/null
    if [ $((n % 3)) -eq 0 ]; then
      used=$(colima ssh --profile "${OMICSFLOW_COLIMA_PROFILE:-omicsflow}" -- sh -c "free -m | awk 'NR==2{print \$3}'" 2>/dev/null | tr -d ' \r')
      [ -n "$used" ] && printf '%s\tvm\tused_MiB\t%s\n' "$ts" "$used"
    fi
    n=$((n + 1))
    sleep 10
  done
) >> mem_samples.tsv 2>/dev/null &
SAMPLER=$!

start=$(date +%s); date -r "$start" '+%Y-%m-%d %H:%M:%S %z' > started.txt
caffeinate -i nf run "$pipeline" -r "$revision" -profile "$profiles" \
  -c "$WS/workflows/config/observability.config" -c "$WS/workflows/config/laptop_resources.config" "$@" \
  --outdir pipeline_out -w work \
  -with-trace trace.txt -with-report report.html -with-timeline timeline.html -with-dag dag.html \
  > nextflow_stdout.log 2>&1
rc=$?
end=$(date +%s); date -r "$end" '+%Y-%m-%d %H:%M:%S %z' > finished.txt
kill "$SAMPLER" 2>/dev/null; wait "$SAMPLER" 2>/dev/null

docker images --no-trunc --format '{{.ID}}\t{{.Repository}}\t{{.Tag}}\t{{.Size}}' | sort > images_after.tsv
: > images_after_detail.tsv
while IFS=$'\t' read -r id repo tag size; do
  arch=$(docker image inspect "$id" --format '{{.Architecture}}' 2>/dev/null)
  printf '%s\t%s\t%s\t%s\t%s\n' "$arch" "$size" "$repo" "$tag" "$id" >> images_after_detail.tsv
done < images_after.tsv
docker system df > docker_df_after.txt 2>&1
host_after=$(host_avail_gib)
printf 'exit_code\t%s\nwall_seconds\t%s\nstarted\t%s\nfinished\t%s\nlabel\t%s\npipeline\t%s\nrevision\t%s\nprofiles\t%s\nhost_free_gib_before\t%s\nhost_free_gib_after\t%s\n' \
  "$rc" "$((end - start))" "$(cat started.txt)" "$(cat finished.txt)" "$label" "$pipeline" "$revision" "$profiles" "$host_before" "$host_after" > timing.tsv
echo "----- $label: exit=$rc wall=$((end - start))s host free ${host_before} -> ${host_after} GiB -----"
if [ "${host_after%.*}" -lt 20 ]; then echo "WARNING: host disk free is ${host_after} GiB, below the 20 GiB floor"; fi
tail -30 nextflow_stdout.log
cat timing.tsv
exit $rc
