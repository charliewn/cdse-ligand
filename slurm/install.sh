#!/bin/bash
# Build the environment on the cluster. Run this ON A LOGIN NODE (it needs the network).
# Takes ~10 minutes.
#
#   ./slurm/install.sh            # CUDA 12.4 wheels (matches the reference run)
#   ./slurm/install.sh cu126      # if the cluster has a newer CUDA
#
# WHY THREE PIP STEPS INSTEAD OF ONE
# ----------------------------------
# torch 2.6 hard-pins  nvidia-cublas-cu12==12.4.5.8, but cuequivariance-ops needs
# nvidia-cublas-cu12>=12.5.0. Both are true and the newer cublas is ABI-compatible (this
# exact combination produced all the reference results), but pip's all-at-once resolver
# refuses to install them together. The fix is to install in order and let cuequivariance
# upgrade cublas in its OWN step, which pip allows because torch is not part of that
# transaction:
#     1. torch            (from the CUDA-specific wheel index)
#     2. requirements-core.txt   (mace, ase, scipy, ... -- no cuequivariance)
#     3. requirements-cueq.txt   (cuequivariance -- upgrades cublas to 12.9.2.10)
# After step 3, `pip check` prints ONE benign note that torch would have preferred the
# older cublas. That warning is expected and harmless -- ignore it.
set -euo pipefail
cd "$(dirname "$0")/.."
CUDA_TAG="${1:-cu124}"
ENVDIR="$PWD/env"
PY="$ENVDIR/bin/python"

# CRITICAL on a cluster with a module-managed conda: `module load python/conda` often sets
# PYTHONPATH to the SHARED admin site-packages. If it is set, our isolated env sees those
# packages too, and pip tries to UNINSTALL read-only admin packages (e.g. wcwidth) and dies
# with a confusing "Permission denied: top_level.txt". Unsetting it makes ./env truly
# isolated. PYTHONNOUSERSITE=1 additionally ignores ~/.local.
unset PYTHONPATH
export PYTHONNOUSERSITE=1

echo "=== building env at $ENVDIR (python 3.11, torch $CUDA_TAG) ==="
# Python 3.11, NOT 3.10: the pinned numpy==2.4.6 requires >=3.11 and will refuse to install.
conda create -p "$ENVDIR" python=3.11 -y
"$PY" -m pip install --upgrade pip

echo "=== step 1/3: torch (owns its own CUDA stack) ==="
"$PY" -m pip install torch==2.6.0 --index-url "https://download.pytorch.org/whl/$CUDA_TAG"

echo "=== step 2/3: the scientific stack (mace, ase, ...) ==="
"$PY" -m pip install -r requirements-core.txt

echo "=== step 3/3: cuequivariance (upgrades cublas past torch's pin -- expected) ==="
"$PY" -m pip install -r requirements-cueq.txt

echo
echo "=== verifying ==="
"$PY" - <<'PYCHECK'
import torch, ase, mace, cuequivariance, cuequivariance_torch, torch_dftd
print(f"torch {torch.__version__}  cuda_built={torch.version.cuda}")
print(f"ase {ase.__version__} | mace {mace.__version__} | cueq {cuequivariance.__version__}")
assert cuequivariance.__version__.startswith("0.6"), \
    "cuequivariance MUST be 0.6.x with torch 2.6 (0.10 needs torch>=2.7 and crashes)"
print("imports OK -- note cuda_available is False on a login node, that is EXPECTED")
print("(a 'pip check' note about torch preferring an older nvidia-cublas is expected too)")
PYCHECK
echo
echo "Next: ./slurm/submit.sh 00_probe"
