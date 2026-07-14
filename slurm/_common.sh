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

PY=./env/bin/python
[ -x "$PY" ] || { echo "FATAL: ./env/bin/python not found. Run slurm/install.sh first."; exit 1; }
