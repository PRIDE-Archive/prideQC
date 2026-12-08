#!/usr/bin/env bash
# Called by the PRIDE publication pipeline (prideqc.trigger.submit-command) after it wrote a
# request file, or by an operator. Starts one publication_trigger.sbatch job, unless one is
# already waiting: that job will take the new request too.
#
# Usage: publication_trigger_submit.sh <config file> [PXD ...]
#   The accessions are only logged; the runner reads all requests from the trigger directory.
# Every path comes from the config file (nextflow/conf/publication_trigger.env.example).
# Prints the Slurm job id (or "pending:<id>"). Exit 0 when a job is queued or already pending.
set -u
config=${1:-}
[ -f "$config" ] || { echo "usage: $0 <config file> [PXD ...]" >&2; exit 2; }
shift
set -a
# shellcheck disable=SC1090
. "$config"
set +a
[ -n "${PRIDEQC_SLURM_BIN_DIR:-}" ] && PATH="$PRIDEQC_SLURM_BIN_DIR:$PATH"
code=${PRIDEQC_TRIGGER_CODE:-${PRIDEQC_SOURCE:-}}
script="$code/nextflow/bin/publication_trigger.sbatch"
[ -f "$script" ] || { echo "PRIDEQC_TRIGGER_CODE wrong: $script" >&2; exit 2; }
[ -n "${PRIDEQC_TRIGGER_DIR:-}" ] || { echo "PRIDEQC_TRIGGER_DIR unset" >&2; exit 2; }
name=${PRIDEQC_TRIGGER_JOB_NAME:-prideqc-pub-trigger}
logs=${PRIDEQC_TRIGGER_LOG_DIR:-$PRIDEQC_TRIGGER_DIR/logs}
mkdir -p "$logs"

pending=$(squeue -h -u "$(id -un)" -n "$name" -t PENDING -o %A 2>/dev/null | head -n 1)
if [ -n "$pending" ]; then
    echo "pending:$pending"
    exit 0
fi
# shellcheck disable=SC2086
exec sbatch --parsable --job-name="$name" --dependency=singleton --output="$logs/%x-%j.log" \
    --export="ALL,PRIDEQC_TRIGGER_CONFIG=$config" ${PRIDEQC_TRIGGER_SBATCH_ARGS:-} "$script"
