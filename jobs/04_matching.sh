#!/bin/bash
#SBATCH --job-name=matching
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=logs/matching_%j.log

Rscript ../code/04_matching.R
