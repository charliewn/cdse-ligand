#!/bin/bash
#SBATCH --job-name=cdse-anneal
#SBATCH --output=logs/anneal-%j.out
#SBATCH --error=logs/anneal-%j.out
#SBATCH --nodes=1 --ntasks=1
#SBATCH --time=08:00:00
source slurm/_common.sh 2>/dev/null || source ../slurm/_common.sh
BEST=$($PY -c "
import json; r=json.load(open('runs/relax/summary.json'))
print(min(r, key=lambda x: x['E_final'])['ic'])") || { echo "run 02_relax first"; exit 1; }
echo "annealing from best 0K candidate: $BEST"
# --resume: if a previous submission of this job was cut off by the time limit, this picks
# up from runs/anneal/restart.xyz instead of starting the 6.5 h of MD over. Harmless on a
# fresh run (there is no restart file to find). So: if it gets evicted, just resubmit.
$PY src/anneal.py "runs/relax/${BEST}_relaxed.xyz" \
    --t-hi 400 --ps-heat 2 --ps-hold 6 --ps-cool 8 --resume --out runs/anneal
$PY src/analyze.py runs/anneal/annealed_relaxed.xyz --out runs/anneal/analysis.json \
    | tee runs/anneal/analysis.txt
$PY src/export.py --gzip
