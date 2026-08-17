# LEON Pilot 4 – Biodiversity Credits - Code repository

## Pipeline 

| Script | ATBD step | What it does |
|---|---|---|
| `code/01_GBIF_data_queries_and_download.ipynb` | A | Downloads GBIF data and prepares species presence tables |
| `code/01_download_tessera.py` | B  | Downloads TESSERA embedding tiles for a bbox or a set of cells |
| `code/02_aggregate_tessera.py` | B  | Aggregates TESSERA tiles to EEA grid cells (1 km) |
| `code/03_bootstrap_ensemble.py` | B | Trains the bootstrap ensemble predictions for each species |
| `code/04_matching.R` | C  | Executes matching of control cells and post-matching balance checks |
| `code/05_predict_posthoc.py` | C  | Applies saved Part B models to post-treatment embeddings |
| `code/06_outcome_quantification.R` | C | Bootstrapped treat-vs-control difference in species probability |

Execute the scripts in the given order.

Scripts are accompanied by shell scripts in `jobs/`, which were used to execute the code on a SLURM cluster.

