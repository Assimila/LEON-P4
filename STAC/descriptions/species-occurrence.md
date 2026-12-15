Occurrence probabilities for grassland and farmland birds in the Netherlands for 2021, produced by LEON Pilot 4 (Biodiversity Credits).

Occurrence is modelled from aggregated embeddings of the 
Temporal Embeddings of Surface Spectra for Earth Representation and Analysis (TESSERA) 
foundation model and citizen-science records from the Global Biodiversity Information Facility (GBIF). 
Each species is an ensemble of bootstrap XGBoost classifiers. 
The mapped value is the ensemble mean probability of occurrence.

## Data

- One GeoParquet per species, named `species_<id>_predictions`.
- Each row is one 1 km EEA reference-grid cell (`eeacellcode`).
- `species` is the scientific name. It is the same on every row of a file.
- `ensemble_prob` is the mean predicted probability of occurrence. 
- `ensemble_std` is the standard deviation across bootstrap members. 
- `pred_0` through `pred_999` are the individual bootstrap probabilities. 
- `actual_presence` is the observed presence or pseudo-absence used in training.
- Probabilities are on [0, 1].
- 1 km. CRS EPSG:3035 (ETRS89-LAEA). Baseline year 2021. Extent is the Netherlands.
