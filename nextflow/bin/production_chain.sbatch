#!/usr/bin/env bash
#SBATCH --job-name=prideqc-chain
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=7-00:00:00
# Codon: run production_loop.py in a chain of Slurm jobs, with no operator action between jobs.
# Each job runs one loop of CHAIN_BATCHES batches. When the loop ends with DONE, or stops with
# SLURM_TIME_LOW, the job submits the next job (afterany dependency on itself) from the next batch.
# Every other loop result (STOP_LOW_SUCCESS, STOP_DOWNLOAD_OUTAGE, LOW_DISK, queue exhausted, ...)
# ends the chain, so a bad batch is never repeated without an operator.
#
# Required environment (pass with sbatch --export=ALL,...):
#   PRIDEQC_SOURCE      pinned source dir (production_loop.py is taken from it)
#   CHAIN_ID            chain name; state in <root>/work/chains/<CHAIN_ID>/
#   CHAIN_ROOT          the --root of the loop
#   CHAIN_FIRST_BATCH   first batch number of this job
# Optional: CHAIN_BATCHES (default 20, max 40), CHAIN_JOB_INDEX (default 1), CHAIN_MAX_JOBS (default 20).
# Arguments: all production_loop.py arguments EXCEPT --root, --loop-id, --first-batch and --batches.
#
# Stop the chain after the current batch: touch <root>/work/chains/<CHAIN_ID>/STOP
#   (the job passes STOP to the running loop, and does not submit a next job).
# No set -e: the job must reach the resubmit decision. Exit code: the loop exit code.
JDK=${PRIDEQC_JDK:-/hps/software/users/juan/pride/java/corretto-17.0.6}
export JAVA_HOME=$JDK JAVA_CMD=$JDK/bin/java NXF_JAVA_HOME=$JDK NXF_VER=${NXF_VER:-26.10.2}
export PATH="$JDK/bin:${PRIDEQC_NXF_BIN_DIR:-$HOME/.local/bin}:/ebi/slurm/codon/scripts/user:/ebi/slurm/codon/bin:/usr/bin:/bin:/usr/sbin:/sbin"
umask 027

: "${CHAIN_BATCHES:=20}" "${CHAIN_JOB_INDEX:=1}" "${CHAIN_MAX_JOBS:=20}"
for v in PRIDEQC_SOURCE CHAIN_ID CHAIN_ROOT CHAIN_FIRST_BATCH; do
    [ -n "${!v:-}" ] || { echo "CHAIN=BLOCKED $v unset"; exit 2; }
done
[ -f "$PRIDEQC_SOURCE/nextflow/bin/production_loop.py" ] || { echo "CHAIN=BLOCKED PRIDEQC_SOURCE wrong"; exit 2; }

chain_dir="$CHAIN_ROOT/work/chains/$CHAIN_ID"
script="$chain_dir/production_chain.sbatch"   # stable copy: Slurm runs a spool copy of $0
mkdir -p "$chain_dir"
[ -f "$script" ] || cp "$0" "$script"
loop_id=$(printf '%s-b%03d' "$CHAIN_ID" "$CHAIN_FIRST_BATCH")
loop_dir="$CHAIN_ROOT/work/loops/$loop_id"

event() {   # event NAME key=value ...: one JSON line in chain.jsonl
    python3 - "$chain_dir/chain.jsonl" "$@" <<'PY'
import datetime, json, sys
row = {"event": sys.argv[2], "utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}
for kv in sys.argv[3:]:
    k, _, v = kv.partition("=")
    row[k] = int(v) if v.lstrip("-").isdigit() else v
line = json.dumps(row, sort_keys=True)
open(sys.argv[1], "a").write(line + "\n")
print(line, flush=True)
PY
}

echo "CHAIN_HOST=$(hostname -f) JOB=${SLURM_JOB_ID:-none} DATE=$(date -u +%FT%TZ)"
if [ -e "$chain_dir/STOP" ]; then
    event CHAIN_STOP reason=STOP_FILE job="${SLURM_JOB_ID:-none}" first_batch="$CHAIN_FIRST_BATCH"
    exit 3
fi
event JOB_START job="${SLURM_JOB_ID:-none}" index="$CHAIN_JOB_INDEX" loop_id="$loop_id" \
    first_batch="$CHAIN_FIRST_BATCH" batches="$CHAIN_BATCHES"

# Pass a chain STOP to the running loop: the loop checks its own STOP file before each batch.
mkdir -p "$loop_dir"
( while sleep 60; do [ -e "$chain_dir/STOP" ] && { touch "$loop_dir/STOP"; exit 0; }; done ) &
watcher=$!

python3 "$PRIDEQC_SOURCE/nextflow/bin/production_loop.py" --root "$CHAIN_ROOT" --loop-id "$loop_id" \
    --first-batch "$CHAIN_FIRST_BATCH" --batches "$CHAIN_BATCHES" "$@"
rc=$?
kill "$watcher" 2>/dev/null

# Loop result: last STOP reason (or DONE) and the next batch (1 + last PASS batch).
read -r result next < <(python3 - "$loop_dir/loop.jsonl" "$CHAIN_FIRST_BATCH" <<'PY'
import json, sys
result, nxt = "NO_LOOP_LOG", int(sys.argv[2])
try:
    rows = [json.loads(l) for l in open(sys.argv[1]) if l.strip()]
except OSError:
    rows = []
for r in rows:
    if r.get("event") == "RESULT" and r.get("verdict") == "PASS":
        nxt = max(nxt, int(r["batch"]) + 1)
    if r.get("event") == "DONE":
        result = "DONE"
    elif r.get("event") == "STOP":
        result = r.get("reason", "STOP").split()[0]
print(result, nxt)
PY
)
event JOB_END job="${SLURM_JOB_ID:-none}" rc="$rc" result="$result" next_batch="$next"

if [ -e "$chain_dir/STOP" ]; then
    event CHAIN_STOP reason=STOP_FILE next_batch="$next"
elif [ "$result" != DONE ] && [ "$result" != SLURM_TIME_LOW ]; then
    event CHAIN_STOP reason="$result" next_batch="$next"
elif [ "$next" -le "$CHAIN_FIRST_BATCH" ]; then   # no batch passed: do not loop on an empty job
    event CHAIN_STOP reason="NO_PROGRESS_$result" next_batch="$next"
elif [ "$CHAIN_JOB_INDEX" -ge "$CHAIN_MAX_JOBS" ]; then
    event CHAIN_STOP reason=MAX_JOBS next_batch="$next"
else
    out=$(sbatch --parsable --job-name="${SLURM_JOB_NAME:-prideqc-chain}" \
        --dependency="afterany:${SLURM_JOB_ID:-0}" --output="$chain_dir/slurm-%j.log" \
        --export="ALL,CHAIN_FIRST_BATCH=$next,CHAIN_JOB_INDEX=$((CHAIN_JOB_INDEX + 1))" \
        "$script" "$@" 2>&1)
    if [ $? -eq 0 ]; then
        event SUBMIT_NEXT job="${out%%;*}" first_batch="$next" index=$((CHAIN_JOB_INDEX + 1))
    else
        event CHAIN_STOP reason=SUBMIT_FAILED next_batch="$next" error="$out"
    fi
fi
exit "$rc"
