#!/bin/bash
#SBATCH --job-name=cdse-probe
#SBATCH --output=logs/probe-%j.out
#SBATCH --error=logs/probe-%j.out
#SBATCH --nodes=1 --ntasks=1
#SBATCH --time=00:20:00
source slurm/_common.sh 2>/dev/null || source ../slurm/_common.sh
$PY src/check_geometry.py || exit 1     # 45 assertions, no GPU needed
$PY src/smoke.py                        # GPU probe + timing + size recommendation
