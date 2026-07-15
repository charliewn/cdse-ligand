#!/bin/bash
# Seeding / hysteresis check for the Pb permeability PMF.
#
# Re-runs 3 windows (z = 8, 10, 12 A -- the mid-chain region where a barrier could hide)
# from an INDEPENDENT seed: a fresh ligand shell with the Pb dropped in COLD (not threaded
# down the 0K path), then 6 ps of equilibration so the chains must close and re-open around
# the intruding atom. If the resulting mean force <Fz> matches the original 0K-seeded
# production run, the seeding did not bias the PMF or hide a barrier.
#
# Runs fine on ANY node that mounts /data/rbg (shared NFS) and has a GPU. ~50 min/window,
# ~2.5 h total on one GPU.
#
# USAGE:
#   1) ssh to the node, then:  nvidia-smi          # find a GPU with ~0 MiB used, 0% util
#   2) ./run_hysteresis.sh <that-gpu-index>
#
# To background it so it survives logout:
#   nohup ./run_hysteresis.sh <gpu-index> > logs/hysteresis.log 2>&1 &

set -uo pipefail
cd /data/rbg/users/charlie/nrl/cdse-ligand/t1
GPU="${1:?usage: ./run_hysteresis.sh <gpu-index>   (pick a free one from nvidia-smi)}"
export CUDA_VISIBLE_DEVICES="$GPU"
export OMP_NUM_THREADS=8
mkdir -p runs/permeate/mf_indep logs

echo "hysteresis check | node $(hostname) | GPU $GPU | $(date)"
# fail fast if this node's env/CUDA differs
./env/bin/python -c "import torch; assert torch.cuda.is_available(), 'no GPU visible -- wrong node or bad index'; print('GPU ok:', torch.cuda.get_device_name(0))" || exit 1

for z in 10 8 12; do
  echo ">>> window z=$z  ($(date +%H:%M:%S))"
  ./env/bin/python src/permeate_mf.py --z0 "$z" --nx 6 --ny 6 \
      --ps-equil 6 --ps-prod 10 --seed-tag NONEXISTENT --out runs/permeate/mf_indep
done

echo "DONE $(date)"
echo "compare against the original run with:"
echo "  ./env/bin/python src/compare_hysteresis.py"
