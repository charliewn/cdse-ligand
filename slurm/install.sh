#!/bin/bash
# Build the environment on the cluster. Run this ON A LOGIN NODE (it needs the network).
# Takes ~10 minutes.
#
#   ./slurm/install.sh            # CUDA 12.4 wheels (matches the reference run)
#   ./slurm/install.sh cu126      # if the cluster has a newer CUDA
set -euo pipefail
cd "$(dirname "$0")/.."
CUDA_TAG="${1:-cu124}"
ENVDIR="$PWD/env"

echo "=== building env at $ENVDIR (python 3.11, torch $CUDA_TAG) ==="
# Python 3.11, NOT 3.10: the pinned numpy==2.4.6 requires >=3.11 and will refuse to install.
conda create -p "$ENVDIR" python=3.11 -y

"$ENVDIR/bin/python" -m pip install --upgrade pip

# torch FIRST, from the CUDA-specific index, so pip doesn't pull a CPU-only build
"$ENVDIR/bin/python" -m pip install torch==2.6.0 --index-url "https://download.pytorch.org/whl/$CUDA_TAG"

# then everything else, pinned
"$ENVDIR/bin/python" -m pip install -r requirements.txt

echo
echo "=== verifying ==="
"$ENVDIR/bin/python" - <<'PY'
import torch, ase, mace, cuequivariance, torch_dftd
print(f"torch {torch.__version__}  cuda_built={torch.version.cuda}")
print(f"ase {ase.__version__} | mace {mace.__version__} | cueq {cuequivariance.__version__}")
assert cuequivariance.__version__.startswith("0.6"), \
    "cuequivariance MUST be 0.6.x with torch 2.6 (0.10 needs torch>=2.7 and crashes)"
print("imports OK -- note cuda_available is False on a login node, that is EXPECTED")
PY
echo
echo "Next: ./slurm/submit.sh 00_probe"
