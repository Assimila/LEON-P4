#!/bin/bash
#SBATCH --job-name=outcome_quantification
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/outcome_quantification_%j.log

Rscript ../code/06_outcome_quantification.R
