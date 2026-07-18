# sourced by every slurm script -- sets up the env and prints what we got
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}" || exit 1     # sbatch is always run FROM t1/ (submit.sh cds there)
source slurm/cluster.env

echo "-------------------------------------------------------------"
echo " job    : ${SLURM_JOB_NAME:-local} (${SLURM_JOB_ID:-none})"
echo " node   : $(hostname)"
echo " time   : $(date)"
# nvidia-smi ignores CUDA_VISIBLE_DEVICES and lists every GPU on the node. Under SLURM's
# cgroup you will only see the one allocated to you; elsewhere take the first line.
GPUINFO=$(nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null | head -1)
echo " gpu    : ${GPUINFO:-NONE VISIBLE -- did you forget --gres=gpu:1 ?}"
echo " gpus visible: $(nvidia-smi -L 2>/dev/null | wc -l)  (should be 1 under --gres=gpu:1)"
echo "-------------------------------------------------------------"

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
# NOTE: do NOT set CUDA_VISIBLE_DEVICES. SLURM already pins us to the GPU it allocated;
# overriding it is the classic way to accidentally grab a teammate's GPU (or none at all).

# Isolate from the module-managed shared conda: `module load python/conda` sets PYTHONPATH
# to the admin site-packages, which would let our jobs silently import the WRONG (shared)
# versions of numpy/torch/etc. Unset it so every job uses only ./env.
unset PYTHONPATH
export PYTHONNOUSERSITE=1

PY=./env/bin/python
[ -x "$PY" ] || { echo "FATAL: ./env/bin/python not found. Run slurm/install.sh first."; exit 1; }

# Guard: fail loudly if anything still drags the shared conda onto the path, rather than
# producing subtly wrong numbers.
LEAK=$("$PY" -c "import sys; print(';'.join(p for p in sys.path if 'Software' in p or '/extra/' in p))")
if [ -n "$LEAK" ]; then
  echo "FATAL: shared conda site-packages is on sys.path despite unsetting PYTHONPATH:"
  echo "  $LEAK"
  echo "The env is not isolated. Check ~/.bashrc / the loaded modules for a PYTHONPATH or .pth."
  exit 1
fi
