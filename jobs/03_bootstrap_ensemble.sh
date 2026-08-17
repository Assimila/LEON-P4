#!/bin/bash
#SBATCH --job-name=bootstrap_ensemble
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/bootstrap_%A_%a.log
#SBATCH --array=0-42     # one task per species; set to (n_species - 1)

python ../code/03_bootstrap_ensemble.py $SLURM_ARRAY_TASK_ID
