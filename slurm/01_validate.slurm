#!/bin/bash
#SBATCH --job-name=cdse-validate
#SBATCH --output=logs/validate-%j.out
#SBATCH --error=logs/validate-%j.out
#SBATCH --nodes=1 --ntasks=1
#SBATCH --time=01:00:00
source slurm/_common.sh 2>/dev/null || source ../slurm/_common.sh
# Re-derives the model choice from scratch on THIS machine.
# Expect: mh-1 -> a0=6.118 A, PE chain area=17.16 A^2, decane pair=-293 meV
$PY src/model_matrix.py
