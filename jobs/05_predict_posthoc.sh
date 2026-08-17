#!/bin/bash
#SBATCH --job-name=predict_posthoc
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=logs/predict_posthoc_%j.log

python ../code/05_predict_posthoc.py
