#!/bin/bash
#SBATCH --job-name=aggregate_tessera
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=23:00:00
#SBATCH --output=logs/aggregate_tessera_%j.log

python ../code/02_aggregate_tessera.py \
  --grid eea_grids_filtered_nl.gpkg \
  --tiles_dir data/Tessera \
  --year 2021 \
  --out NL_2021.parquet
