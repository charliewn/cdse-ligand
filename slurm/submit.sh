#!/bin/bash
# Submit a job, injecting the settings from cluster.env.
#
# WHY THIS WRAPPER EXISTS: #SBATCH lines are read by SLURM *before* any shell code runs,
# so they cannot use variables from cluster.env. Passing the same flags on the sbatch
# COMMAND LINE overrides the #SBATCH directives -- so you edit cluster.env in one place
# and every job picks it up.
#
#   ./slurm/submit.sh 00_probe
#   ./slurm/submit.sh 02_relax
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/cluster.env

JOB="${1:?usage: ./slurm/submit.sh <00_probe|01_validate|02_relax|03_anneal>}"
SCRIPT="slurm/${JOB}.slurm"
[ -f "$SCRIPT" ] || { echo "no such job: $SCRIPT"; exit 1; }
mkdir -p logs runs

ARGS=(-p "$PARTITION" --gres="$GRES" -c "$CPUS" --mem="$MEM")
[ -n "${ACCOUNT:-}" ] && ARGS+=(-A "$ACCOUNT")
[ -n "${QOS:-}"     ] && ARGS+=(-q "$QOS")

echo "submitting $SCRIPT"
echo "  sbatch ${ARGS[*]}"
sbatch "${ARGS[@]}" "$SCRIPT"
echo
echo "watch it with:   squeue -u $USER"
echo "read the log:    tail -f logs/${JOB#*_}-<jobid>.out"
echo "cancel it with:  scancel <jobid>"
