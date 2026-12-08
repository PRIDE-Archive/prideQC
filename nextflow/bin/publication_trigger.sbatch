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
"${PRIDEQC_PYTHON:-python3}" "$code/nextflow/bin/publication_trigger.py" --config "$PRIDEQC_TRIGGER_CONFIG" run
