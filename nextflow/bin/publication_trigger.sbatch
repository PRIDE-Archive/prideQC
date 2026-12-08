#!/usr/bin/env bash
#SBATCH --job-name=prideqc-pub-trigger
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=2-00:00:00
# Codon: process the prideQC on-publication requests (publication_trigger.py run) in one Slurm job.
# The Nextflow controller of each accession runs in this job and submits the QC tasks.
#
# Every path comes from the KEY=VALUE config file named by PRIDEQC_TRIGGER_CONFIG
# (see nextflow/conf/publication_trigger.env.example). The file is read by bash here (quote
# values with spaces) and by publication_trigger.py. Nothing is built into this script.
# Submit with publication_trigger_submit.sh, or:
#   sbatch --export=ALL,PRIDEQC_TRIGGER_CONFIG=<config> --output=<log dir>/%x-%j.log publication_trigger.sbatch
# When the job ends (also at the Slurm time limit), it queues the next job for the time the
# earliest waiting request (a deferred retry, or one recovered from this job) is due, so a
# retry never depends on a new publication. publication_trigger_submit.sh pulls that job
# forward when a new publication request comes.
# No set -e: the exit code is the runner exit code (0 ok, 3 a request FAILED, 2 BLOCKED).
[ -f "${PRIDEQC_TRIGGER_CONFIG:-}" ] || { echo "TRIGGER=BLOCKED PRIDEQC_TRIGGER_CONFIG unset or missing"; exit 2; }
set -a
# shellcheck disable=SC1090
. "$PRIDEQC_TRIGGER_CONFIG"
set +a
[ -z "${NXF_VER:-}" ] && unset NXF_VER   # empty: the Nextflow launcher default
code=${PRIDEQC_TRIGGER_CODE:-${PRIDEQC_SOURCE:-}}
[ -f "$code/nextflow/bin/publication_trigger.py" ] || { echo "TRIGGER=BLOCKED PRIDEQC_TRIGGER_CODE wrong"; exit 2; }
if [ -n "${PRIDEQC_JDK:-}" ]; then
    export JAVA_HOME=$PRIDEQC_JDK JAVA_CMD=$PRIDEQC_JDK/bin/java NXF_JAVA_HOME=$PRIDEQC_JDK
    PATH="$PRIDEQC_JDK/bin:$PATH"
fi
[ -n "${PRIDEQC_NXF_BIN_DIR:-}" ] && PATH="$PRIDEQC_NXF_BIN_DIR:$PATH"
[ -n "${PRIDEQC_SLURM_BIN_DIR:-}" ] && PATH="$PRIDEQC_SLURM_BIN_DIR:$PATH"
export PATH
umask 027
echo "TRIGGER_HOST=$(hostname -f) JOB=${SLURM_JOB_ID:-none} DATE=$(date -u +%FT%TZ)"

next_job() {   # queue the next run for the earliest waiting request (nothing waiting: no job)
    trap - TERM EXIT
    local due
    due=$("${PRIDEQC_PYTHON:-python3}" "$code/nextflow/bin/publication_trigger.py" \
        --config "$PRIDEQC_TRIGGER_CONFIG" next-due 2>/dev/null)
    if [ -n "$due" ]; then
        # a killed run is recovered by the next job: start it a few minutes later at the earliest
        [ "$due" -lt "$(( $(date +%s) + 300 ))" ] && due=$(( $(date +%s) + 300 ))
        echo "TRIGGER_NEXT $(PRIDEQC_TRIGGER_BEGIN="$due" "$code/nextflow/bin/publication_trigger_submit.sh" \
            "$PRIDEQC_TRIGGER_CONFIG" 2>&1)"
    fi
}
# Slurm sends TERM at the time limit: the runner stops, the next job still gets queued
trap 'next_job; exit 143' TERM
trap next_job EXIT
"${PRIDEQC_PYTHON:-python3}" "$code/nextflow/bin/publication_trigger.py" --config "$PRIDEQC_TRIGGER_CONFIG" run &
wait $!
rc=$?
next_job
exit "$rc"
