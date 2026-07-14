#!/bin/bash
# Self-contained conda env for the CdSe-ligand / MACE work.
set -x
ENVDIR=/data/rbg/users/charlie/nrl/cdse-ligand/t1/env
source /data/rbg/users/charlie/miniconda3/etc/profile.d/conda.sh
conda create -p $ENVDIR python=3.11 -y || exit 1
conda activate $ENVDIR || exit 1
python -m pip install --upgrade pip
# torch matching the cu124 driver (12.4) already proven to work in the 'bg' env
python -m pip install torch==2.6.0 --index-url https://download.pytorch.org/whl/cu124 || exit 1
python -m pip install mace-torch ase torch-dftd || exit 1
python -c "import torch, ase, mace; print('OK torch', torch.__version__, 'cuda', torch.cuda.is_available(), '| ase', ase.__version__, '| mace', mace.__version__)"
