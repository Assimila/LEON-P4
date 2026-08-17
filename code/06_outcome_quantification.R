# Part C - Step 4: outcome quantification.

library(tidyverse)
library(arrow)
library(boot)

# ---- config ------------------------------------------------------------
match_method   <- "Genetic"   # which matching method's units to evaluate
out_dir        <- "impact_eval"
matched_units  <- read_csv(file.path(out_dir, paste0("matched_units_", match_method, ".csv")), show_col_types = FALSE)
model_folder   <- "models"     # Part B output (step 03), for the AUC quality gate
AUC_THRESH     <- 0.7
R_BOOT         <- 999

# ---- qualifying species (Part B AUC-ROC >= 0.7) -------------------------
summaries_df <- list.files(file.path(model_folder, "summary"), full.names = TRUE) %>%
  map(read_parquet) %>% bind_rows()
selected_sp <- summaries_df %>% filter(mean_auc_roc >= AUC_THRESH) %>% pull(species)

# ---- post-treatment predictions for matched cells only -------------------
probs <- list.files(file.path(out_dir, "predictions"), pattern = "_predictions\\.parquet$", full.names = TRUE) %>%
  map(read_parquet) %>% list_rbind() %>%
  filter(species %in% selected_sp, eeacellcode %in% matched_units$eeacellcode) %>%
  left_join(matched_units %>% select(eeacellcode, treat, weights), by = "eeacellcode")

# Cell-level probability: mean across qualifying species
cell_probs <- probs %>%
  group_by(eeacellcode, treat, weights) %>%
  summarise(prob = mean(ensemble_prob, na.rm = TRUE), .groups = "drop")

# ---- bootstrap the weighted treat-control difference (ATT) ---------------
boot_diff <- function(data, R = R_BOOT) {
  stat <- function(d, i) {
    d <- d[i, ]
    weighted.mean(d$prob[d$treat == 1], d$weights[d$treat == 1]) -
      weighted.mean(d$prob[d$treat == 0], d$weights[d$treat == 0])
  }
  b  <- boot(data, stat, R = R, strata = data$treat)
  ci <- boot.ci(b, type = "bca")
  tibble(diff = b$t0, se = sd(b$t), ci_lo = ci$bca[4], ci_hi = ci$bca[5])
}

set.seed(123)
result <- boot_diff(cell_probs)
print(result)
write_csv(result, file.path(out_dir, "treatment_effect.csv"))

# ---- quick visual: treat vs control mean probability ----------------------
group_means <- cell_probs %>%
  group_by(treat) %>%
  summarise(mean = weighted.mean(prob, weights), se = sd(prob) / sqrt(n()), .groups = "drop") %>%
  mutate(group = factor(ifelse(treat == 1, "treat", "control"), levels = c("treat", "control")))

ggplot(group_means, aes(group, mean)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), width = 0.1) +
  labs(x = NULL, y = "Mean species probability (matched cells)") +
  theme_bw()
ggsave(file.path(out_dir, "treatment_effect.png"), width = 5, height = 4)
