#!/bin/bash
#SBATCH --job-name=cdse-ligand
#SBATCH --output=logs/slurm-%j.out
#SBATCH --error=logs/slurm-%j.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1                 # ONE GPU. MACE cannot split one system across GPUs.
#SBATCH --mem=32G
#SBATCH --time=14:00:00              # stage1 ~4.5 h + anneal ~6.5 h, with headroom
# #SBATCH --partition=<your-partition>   <-- set this; every cluster names them differently
# #SBATCH --constraint=a100              <-- ask for A100-class if the cluster is mixed
#
# ---------------------------------------------------------------------------------------
# Reproduce the T1 result on a SLURM cluster.
#
#   sbatch run.slurm                 # full pipeline: 12-start relax, then anneal
#   sbatch run.slurm relax           # just the 0 K ground-state search (~4.5 h)
#   sbatch run.slurm anneal          # just the anneal (needs runs/relax/ to exist)
#
# To split the 12 relaxations over 12 GPUs instead (finishes in ~25 min), use the array
# version at the bottom of this file.
#
# TIMING is for one A100-40GB: ~1.0 s per force call (float64) at 3392 atoms. On a
# different card, scale from that. On <40 GB you must shrink NX (see notes/PLAN.md).
# ---------------------------------------------------------------------------------------
set -uo pipefail
cd "$SLURM_SUBMIT_DIR" || exit 1
mkdir -p logs runs

STAGE="${1:-all}"
PY=./env/bin/python

# SLURM already gives us exactly one GPU; do NOT set CUDA_VISIBLE_DEVICES ourselves here
# (that is only needed on the un-scheduled box this was developed on).
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}

echo "host=$(hostname)  job=${SLURM_JOB_ID:-none}  stage=$STAGE  $(date)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

# Fail fast if the env or the model did not make it across the rsync.
$PY -c "
import sys; sys.path.insert(0,'src')
import torch, mace, ase
from calc import MODEL
print(f'torch {torch.__version__} cuda={torch.cuda.is_available()} | mace {mace.__version__} | ase {ase.__version__}')
print('model:', MODEL)
assert torch.cuda.is_available(), 'no GPU visible'
" || { echo 'ENVIRONMENT CHECK FAILED — see notes/CLUSTER.md'; exit 1; }

NX=8; NY=8; NC_TOP=12; NC_BOT=2; N_ML=4

if [ "$STAGE" = "all" ] || [ "$STAGE" = "relax" ]; then
  echo "=== STAGE 1: 12-start 0 K relaxation (~4.5 h on one A100) ==="
  $PY src/relax.py --ic all --nx $NX --ny $NY --n-ml $N_ML \
      --nc-top $NC_TOP --nc-bot $NC_BOT --fmax 0.02 --max-steps 1500 --out runs/relax
  $PY src/analyze.py "runs/relax/*_relaxed.xyz" --out runs/relax/analysis.json \
      | tee runs/relax/analysis.txt
fi

if [ "$STAGE" = "all" ] || [ "$STAGE" = "anneal" ]; then
  BEST=$($PY -c "
import json; r=json.load(open('runs/relax/summary.json'))
print(min(r, key=lambda x: x['E_final'])['ic'])")
  echo "=== STAGE 2: anneal from '$BEST' (~6.5 h) ==="
  $PY src/anneal.py "runs/relax/${BEST}_relaxed.xyz" \
      --t-hi 400 --ps-heat 2 --ps-hold 6 --ps-cool 8 --out runs/anneal
  $PY src/analyze.py runs/anneal/annealed_relaxed.xyz --out runs/anneal/analysis.json \
      | tee runs/anneal/analysis.txt
fi

$PY src/export.py --gzip
echo "done $(date)"

# ---------------------------------------------------------------------------------------
# ARRAY VERSION — 12 relaxations in parallel, one GPU each. Wall clock ~25 min instead of
# 4.5 h. Save as run_array.slurm and `sbatch run_array.slurm`, then `sbatch run.slurm anneal`.
#
#   #SBATCH --array=0-11
#   #SBATCH --gres=gpu:1
#   ICS=(straight straight_j10a straight_j10b straight_100 tilt15_110 tilt25_110 \
#        tilt34_110 tilt25_100 tilt34_100 disordered tilt20_110r tilt25_225)
#   ./env/bin/python src/relax.py --ic ${ICS[$SLURM_ARRAY_TASK_ID]} --out runs/relax
#
# relax.py is resumable: it skips any IC that already has a .json, so re-running is free
# and a partially-failed array can just be resubmitted.
# ---------------------------------------------------------------------------------------
