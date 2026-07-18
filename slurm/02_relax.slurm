#!/bin/bash
#SBATCH --job-name=cdse-relax
#SBATCH --output=logs/relax-%j.out
#SBATCH --error=logs/relax-%j.out
#SBATCH --nodes=1 --ntasks=1
#SBATCH --time=03:00:00
source slurm/_common.sh 2>/dev/null || source ../slurm/_common.sh
# 12 independent starts, sequentially, on ONE GPU (~4.5 h on an A100).
#
# WHY --time=04:00:00 AND NOT 08:00:00, even though the job may need ~4.5 h:
# Your teammates are running 41-day and UNLIMITED jobs, and someone is already PENDING on
# Resources. SLURM's BACKFILL scheduler will slip a short job ahead of a long pending one
# if it can prove the short job finishes before the long one's resources are needed. A
# 4 h request backfills; a padded 8 h one may not, and you would wait behind them.
#
# This is safe ONLY because relax.py is RESUMABLE: it skips any start that already wrote a
# .json. If the time limit cuts it off, just resubmit -- it continues where it stopped and
# recomputes nothing. Shorter asks + resume beats one long ask on a busy cluster.
$PY src/relax.py --ic all --nx $NX --ny $NX --n-ml 4 --nc-top 12 --nc-bot 2 \
    --fmax 0.02 --max-steps 1500 --out runs/relax
$PY src/analyze.py "runs/relax/*_relaxed.xyz" --out runs/relax/analysis.json \
    | tee runs/relax/analysis.txt
