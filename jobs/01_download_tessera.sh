#!/bin/bash
#SBATCH --job-name=download_tessera
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/download_tessera_%j.log

# Baseline year (Part B). For the Part C post-treatment year, swap --bbox
# for: --cells matched_units_Genetic.csv --grid eea_grids_filtered_nl.gpkg
python ../code/01_download_tessera.py \
  --year 2021 \
  --bbox 3.3152 50.7422 7.2181 53.6272
