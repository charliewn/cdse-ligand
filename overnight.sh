#!/bin/bash
# Overnight production run, ONE GPU. Launched 2026-07-13.
#
# Budget (measured: ~1.0 s/force-call float64, ~0.74 s float32 at 3392 atoms):
#   STAGE 1  12-start 0 K relaxation      ~5.0 h   <- the answer
#   STAGE 2  analysis + figures           ~5 min
#   STAGE 3  16 ps anneal -> quench       ~6.5 h   <- the check
#   STAGE 4  analysis of the annealed     ~5 min
#                                         ~12 h total
#
# Everything is written INCREMENTALLY (one json per IC), so if this is killed part-way the
# completed initial conditions are still usable. Stage 3 is skipped if stage 1 didn't finish.
set -uo pipefail
cd "$(dirname "$0")"

GPU="${1:?usage: overnight.sh <gpu-index>}"
export CUDA_VISIBLE_DEVICES="$GPU"
export OMP_NUM_THREADS=8          # be polite on a shared box (96 cores, many users)
export MKL_NUM_THREADS=8

PY=./env/bin/python
NX=8; NY=8; NC_TOP=12; NC_BOT=2; N_ML=4
mkdir -p runs logs

echo "=================================================================="
echo " CdSe nanoplatelet ligand ground state -- production run"
echo " GPU $GPU | ${NX}x${NY} cells | C${NC_TOP} ligands | started $(date)"
echo "=================================================================="

# ---------------- STAGE 1: 0 K multi-start ground-state search ----------------
echo; echo "### STAGE 1: 12-start 0 K relaxation  (expect ~5 h) ###"; date
$PY src/relax.py --ic all --nx $NX --ny $NY --n-ml $N_ML \
    --nc-top $NC_TOP --nc-bot $NC_BOT --fmax 0.02 --max-steps 1500 \
    --out runs/relax
S1=$?
echo "### STAGE 1 exit=$S1 ###"; date

# ---------------- STAGE 2: analysis of the 0 K candidates ----------------
echo; echo "### STAGE 2: analysis ###"
$PY src/analyze.py "runs/relax/*_relaxed.xyz" --out runs/relax/analysis.json \
    2>&1 | tee runs/relax/analysis.txt
$PY src/viz.py "runs/relax/*_relaxed.xyz" "runs/relax/straight_initial.xyz" --out runs/png

# ---------------- STAGE 3: anneal the winner ----------------
if [ -f runs/relax/summary.json ]; then
  BEST=$($PY -c "
import json; r=json.load(open('runs/relax/summary.json'))
print(min(r, key=lambda x: x['E_final'])['ic'])")
  echo; echo "### STAGE 3: anneal from best 0K candidate '$BEST'  (expect ~6.5 h) ###"; date
  $PY src/anneal.py "runs/relax/${BEST}_relaxed.xyz" \
      --t-hi 400 --ps-heat 2 --ps-hold 6 --ps-cool 8 --out runs/anneal
  echo "### STAGE 3 exit=$? ###"; date

  echo; echo "### STAGE 4: analysis of the annealed structure ###"
  $PY src/analyze.py runs/anneal/annealed_relaxed.xyz --out runs/anneal/analysis.json \
      2>&1 | tee runs/anneal/analysis.txt
  $PY src/viz.py runs/anneal/annealed_relaxed.xyz --out runs/png
else
  echo "!!! stage 1 produced no summary.json -- skipping the anneal !!!"
fi

echo; echo "=================================================================="
echo " ALL DONE  $(date)"
echo "=================================================================="
touch runs/DONE
