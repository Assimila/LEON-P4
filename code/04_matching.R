# Part C : propensity-score matching.
#
# Identifies control EEA cells comparable to a set of "treated" cells, using TESSERA embeddings plus species richness and % cropland as covariates. A dimensionality reduction analysis is applied to the TESSERA embeddings to select the most informative bands for thew matching models.
# Three matching algorithms are run in parallel: Random Forest, Genetic, PSM) 
# Inputs:  eea_grids_filtered_nl.gpkg (Part A), NL_2021.parquet (step 02), Part B predictions/summary parquet files (step 03)
# Outputs: matched_units_<method>.csv, balance_summary.csv, balance_detail.csv

library(tidyverse)
library(arrow)
library(sf)
library(terra)
library(MatchIt)
library(ranger)

# ---- config ----------------------------------------------------------------
grid_path      <- "eea_grids_filtered_nl.gpkg"
tessera_path   <- "NL_2021.parquet"
model_folder   <- "models"                    # output of 03_bootstrap_ensemble.py
clc_raster     <- "CLCplus_LULUCF_2021_100m.tif"
out_dir        <- "impact_eval"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

AUC_THRESH  <- 0.7   # Part B quality gate: species carried into Part C
CUM_VAR     <- 0.90  # cumulative variance explained by retained PCs
CALIPER_SD  <- 0.5   # matching caliper, in standard deviations
BUFFER_M    <- 3000  # exclusion buffer around treated cells (metres)

# ---- 1. Tessera embeddings --------------------------------------------------
tessera_raw <- read_parquet(tessera_path) %>%
  filter(!is.na(mean)) %>%
  rename(eeacellcode = CELLCODE)

embedding_mat <- do.call(rbind, tessera_raw$mean)
colnames(embedding_mat) <- paste0("e", seq_len(ncol(embedding_mat)))
tessera <- bind_cols(tibble(eeacellcode = tessera_raw$eeacellcode), as_tibble(embedding_mat))

# ---- 2. Part B species probabilities (AUC-qualifying species only) --------
summary_files <- list.files(file.path(model_folder, "summary"), full.names = TRUE)
summaries_df  <- map(summary_files, read_parquet) %>% bind_rows()
selected_sp   <- summaries_df %>% filter(mean_auc_roc >= AUC_THRESH) %>% pull(species)

pred_files <- list.files(file.path(model_folder, "predictions"), full.names = TRUE)
species_probs_dat <- map(pred_files, \(f) {
  read_parquet(f) %>% select(eeacellcode, species, actual_presence, ensemble_prob)
}) %>% list_rbind() %>% filter(species %in% selected_sp)

species_probs <- species_probs_dat %>% select(-actual_presence) %>%
  pivot_wider(names_from = species, values_from = ensemble_prob)
species_presc <- species_probs_dat %>% select(-ensemble_prob) %>%
  pivot_wider(names_from = species, values_from = actual_presence)

# Per-cell summary covariates: mean predicted probability, total observed species
d_species <- species_probs %>%
  rowwise() %>% mutate(mean_prob = mean(c_across(where(is.numeric)), na.rm = TRUE)) %>% ungroup() %>%
  left_join(
    species_presc %>% rowwise() %>%
      mutate(tot_presc = as.integer(sum(c_across(where(is.numeric)), na.rm = TRUE))) %>%
      ungroup() %>% select(eeacellcode, tot_presc),
    by = "eeacellcode"
  )

matching_data <- tessera %>%
  inner_join(d_species %>% select(eeacellcode, mean_prob, tot_presc), by = "eeacellcode")

# ---- % cropland covariate (from CLCplus LULUCF raster) -----------------
eea_grids <- read_sf(grid_path)
clc <- rast(clc_raster)
cropland_classes <- c("31: CL Burnt areas", "32: CL Annual crops",
                       "33: CL Perennial crops", "34: CL Other cropland")

eea_vect <- eea_grids %>% mutate(.row_id = row_number()) %>% vect() %>% project(crs(clc))
clc_extract <- extract(crop(clc, eea_vect), eea_vect, touches = FALSE) %>% rename(value = 2)

cropland_pct <- clc_extract %>%
  group_by(ID) %>%
  summarise(pct_cropland = sum(value %in% cropland_classes, na.rm = TRUE) / sum(!is.na(value)), .groups = "drop")

eea_grids <- eea_grids %>%
  mutate(.row_id = row_number()) %>%
  left_join(cropland_pct %>% rename(.row_id = ID), by = ".row_id") %>%
  select(-.row_id) %>%
  rename(eeacellcode = CELLCODE)

matching_data <- matching_data %>%
  inner_join(eea_grids %>% st_drop_geometry() %>% select(eeacellcode, pct_cropland), by = "eeacellcode")

# ---- 4. Selection of "treatment" cells (SIMULATED for now) ----------------------
set.seed(42)
high_cropland <- eea_grids %>% filter(pct_cropland >= 0.7, n_species_2024 >= 2)

seed_cell  <- high_cropland %>% slice_sample(n = 1)
neighbours <- high_cropland %>%
  filter(st_intersects(geom, st_buffer(st_centroid(seed_cell$geom), 1500), sparse = FALSE)[, 1],
         eeacellcode != seed_cell$eeacellcode)
treatment_cells <- bind_rows(seed_cell, neighbours %>% slice_sample(n = min(1, nrow(neighbours))))

matching_data <- matching_data %>%
  mutate(treat = as.integer(eeacellcode %in% treatment_cells$eeacellcode))

buffer_union <- st_union(st_buffer(st_centroid(st_geometry(treatment_cells)), BUFFER_M))
buffer_codes <- eea_grids %>%
  filter(st_intersects(geom, buffer_union, sparse = FALSE)[, 1]) %>%
  pull(eeacellcode) %>%
  setdiff(treatment_cells$eeacellcode)

match_df <- matching_data %>%
  filter(!eeacellcode %in% buffer_codes, !is.na(pct_cropland)) %>%
  as.data.frame()

# ---- 5. Dimensionality reduction: ---------

embedding_cols <- paste0("e", 1:128)
pca      <- prcomp(as.matrix(match_df[, embedding_cols]), center = FALSE, scale. = FALSE)
cum_var  <- cumsum(pca$sdev^2) / sum(pca$sdev^2)
n_pcs    <- which(cum_var >= CUM_VAR)[1]
load_mat <- abs(pca$rotation[, 1:n_pcs, drop = FALSE])
top_vars <- unique(apply(load_mat, 2, \(col) rownames(load_mat)[which.max(col)]))

cov_cols <- c(top_vars, "tot_presc", "pct_cropland")
cat(n_pcs, "PCs ->", length(cov_cols), "covariates:", paste(cov_cols, collapse = ", "), "\n")

match_formula <- as.formula(paste("treat ~", paste(cov_cols, collapse = " + ")))
match_df[, cov_cols] <- scale(match_df[, cov_cols])   # z-score so no covariate dominates by scale

# ---- 6. Matching: Random Forest / Genetic / PSM propensity scores ---------
safe_matchit <- function(label, ...) {
  tryCatch(matchit(...), error = function(e) { message(label, " failed: ", conditionMessage(e)); NULL })
}

rf_ps <- ranger(match_formula, data = match_df %>% mutate(treat = factor(treat)),
                 probability = TRUE, num.trees = 500, min.node.size = 10,
                 seed = 1234, num.threads = 1)$predictions[, "1"]

# ratio = NULL (not the matchit default) -> 1-to-many matching within the caliper

models <- list(
  RF      = safe_matchit("RF", match_formula, data = match_df, method = "nearest", distance = rf_ps,
                          replace = TRUE, ratio = NULL, caliper = CALIPER_SD, std.caliper = TRUE, estimand = "ATT"),
  Genetic = safe_matchit("Genetic", match_formula, data = match_df, method = "genetic",
                          replace = TRUE, ratio = NULL, caliper = CALIPER_SD, std.caliper = TRUE, estimand = "ATT"),
  PSM     = safe_matchit("PSM", match_formula, data = match_df, method = "nearest", distance = "glm",
                          replace = TRUE, ratio = NULL, caliper = CALIPER_SD, std.caliper = TRUE, estimand = "ATT")
) %>% Filter(Negate(is.null), .)

stopifnot("All matching methods failed" = length(models) > 0)

# ---- 7. Covariate balance (SMD < 0.25) -------------------------------------
balance_summary <- map_dfr(names(models), function(nm) {
  sm  <- summary(models[[nm]], standardize = TRUE)
  smd <- sm$sum.matched[, "Std. Mean Diff."]
  nn  <- sm$nn
  tibble(method = nm, n_treated = nn["All", "Treated"], n_matched = nn["Matched", "Treated"],
         pct_treated_matched = nn["Matched", "Treated"] / nn["All", "Treated"],
         n_balanced = sum(abs(smd) < 0.25, na.rm = TRUE), n_covs = length(smd),
         tot_presc_smd = abs(smd["tot_presc"]), pct_crop_smd = abs(smd["pct_cropland"]),
         all_balanced = all(abs(smd) < 0.25, na.rm = TRUE))
})

balance_detail <- map_dfr(names(models), function(nm) {
  summary(models[[nm]], standardize = TRUE)$sum.matched %>%
    as.data.frame() %>% rownames_to_column("covariate") %>% mutate(method = nm)
})

write_csv(balance_summary, file.path(out_dir, "balance_summary.csv"))
write_csv(balance_detail, file.path(out_dir, "balance_detail.csv"))
print(balance_summary)

# ---- 8. Matched-unit tables (one row per treated/control cell) ------------
walk(names(models), function(nm) {
  m  <- models[[nm]]
  mm <- m$match.matrix
  treated_ids <- as.integer(rownames(mm))

  # Each treated unit -> subclass id; its matched controls inherit the same id (the same cell cna be selected more than once since replace = TRUE )
  subclass_map <- map_dfr(seq_len(nrow(mm)), function(i) {
    ctrl_idx <- as.integer(mm[i, ]); ctrl_idx <- ctrl_idx[!is.na(ctrl_idx)]
    bind_rows(tibble(.row_id = treated_ids[i], subclass = i),
              tibble(.row_id = ctrl_idx, subclass = i))
  })

  match.data(m, data = match_df) %>%
    mutate(.row_id = as.integer(rownames(.))) %>%
    left_join(subclass_map, by = ".row_id") %>%
    select(eeacellcode, treat, weights, subclass) %>%
    arrange(subclass, desc(treat)) %>%
    write_csv(file.path(out_dir, paste0("matched_units_", nm, ".csv")))
})

cat("Results written to:", out_dir, "\n")
