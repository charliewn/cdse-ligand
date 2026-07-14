#!/bin/bash
# T1: ground-state (0 K) structure of alkyl-carboxylate ligands on a CdSe(001) nanoplatelet.
#
# USAGE
#   ./run.sh relax   [GPU]     # STAGE 1 -- the main run.  ~5 h on one A100
#   ./run.sh anneal  [GPU]     # STAGE 2 -- optional check. ~8 h on one A100
#   ./run.sh analyze [GPU]     # analysis + figures.        ~1 min
#   ./run.sh validate [GPU]    # re-run the model validation. ~20 min
#
# This box is SHARED and has no scheduler. Pass a GPU index explicitly, or let it pick the
# emptiest one. Check `nvidia-smi` first and take a GPU nobody else is on.
set -euo pipefail
cd "$(dirname "$0")"

PY=./env/bin/python
STAGE="${1:-relax}"
GPU="${2:-$($PY -c 'import sys; sys.path.insert(0,"src"); from calc import pick_free_gpu; print(pick_free_gpu())')}"
export CUDA_VISIBLE_DEVICES="$GPU"
echo "[run.sh] stage=$STAGE  GPU=$GPU  ($(date))"

# --- system size --------------------------------------------------------------
# 8x8 surface cells = 3392 atoms, 34.6 x 34.6 A, 64 live C12 ligands.  ~1.0 s/force call,
# ~16 GiB in float64.  For a faster first look use NX=6 (1908 atoms, ~0.5 s/call);
# for better tail statistics use NX=10 (5300 atoms, ~1.3 s/call, ~25 GiB -- needs an empty GPU).
NX=8
NY=8
NC_TOP=12          # dodecanoate on the live face
NC_BOT=2           # acetate on the frozen face (charge-correct, and 30 atoms/site cheaper)
N_ML=4             # 4 ML NPL = 5 Cd + 4 Se planes = 12.2 A, the standard experimental platelet

case "$STAGE" in
  validate)
    $PY src/model_matrix.py
    ;;

  relax)
    # 12 independent starts (upright / tilted / disordered). Lowest final energy wins.
    # Each is ~25 min; they are INDEPENDENT, so to use 3 GPUs at once instead run e.g.
    #   ./run.sh relax 2 &   # then edit --ic to split the list, see notes/PLAN.md
    $PY src/relax.py --ic all --nx $NX --ny $NY --n-ml $N_ML \
        --nc-top $NC_TOP --nc-bot $NC_BOT \
        --fmax 0.02 --max-steps 1500 --out runs/relax
    $PY src/analyze.py "runs/relax/*_relaxed.xyz" --out runs/relax/analysis.json \
        | tee runs/relax/analysis.txt
    $PY src/viz.py "runs/relax/*_relaxed.xyz" "runs/relax/straight_initial.xyz" --out runs/png
    ;;

  anneal)
    # Anneal the BEST 0 K candidate: 400 K hold, slow cool, quench, re-relax.
    BEST=$($PY -c "
import json; r=json.load(open('runs/relax/summary.json'))
print(min(r, key=lambda x: x['E_final'])['ic'])")
    echo "[run.sh] annealing from best 0K candidate: $BEST"
    $PY src/anneal.py "runs/relax/${BEST}_relaxed.xyz" \
        --t-hi 400 --ps-heat 2 --ps-hold 8 --ps-cool 10 --out runs/anneal
    $PY src/analyze.py runs/anneal/annealed_relaxed.xyz --out runs/anneal/analysis.json \
        | tee runs/anneal/analysis.txt
    $PY src/viz.py runs/anneal/annealed_relaxed.xyz --out runs/png
    ;;

  analyze)
    $PY src/analyze.py "runs/relax/*_relaxed.xyz" runs/anneal/annealed_relaxed.xyz \
        --out runs/analysis.json | tee runs/analysis.txt
    ;;

  *) echo "unknown stage: $STAGE"; exit 1 ;;
esac
echo "[run.sh] done ($(date))"
