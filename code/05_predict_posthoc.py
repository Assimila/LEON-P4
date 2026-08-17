"""
Part C -  ex-post species probability prediction.

Loads bootstrap models for species with AUC-ROC >= 0.7 and applies them to the post-treatment TESSERA embeddings (e.g. 2025 in this example)

Inputs:  models/summary/*.parquet, models/models/species_<idx>/*.json (step 03)
         tessera_aggregates.parquet - matched-cell embeddings for the
         post-treatment year (step 02, run with --cells)
Outputs: predictions/species_<idx>_predictions.parquet

Usage:
    python 05_predict_posthoc.py
"""
import os
import numpy as np
import pandas as pd
from xgboost import XGBClassifier

MODEL_FOLDER = "models"                          # output of 03_bootstrap_ensemble.py
TESSERA_POSTTREATMENT = "tessera_aggregates.parquet"  # output of 02_aggregate_tessera.py (--cells)
PRED_DIR = "impact_eval/predictions"
AUC_THRESH = 0.7


def load_qualifying_species():
    summary_dir = os.path.join(MODEL_FOLDER, "summary")
    summaries = [pd.read_parquet(os.path.join(summary_dir, f)) for f in os.listdir(summary_dir)]
    summary_df = pd.concat(summaries, ignore_index=True)
    return summary_df[summary_df["mean_auc_roc"] >= AUC_THRESH]


def load_tessera_features():
    df = pd.read_parquet(TESSERA_POSTTREATMENT)
    df = df[df["mean"].notna()].reset_index(drop=True)
    X = np.array(df["mean"].tolist(), dtype=np.float32)
    return df["CELLCODE"].values, X


def predict_species(species_idx, species_name, X, eeacellcodes):
    model_dir = os.path.join(MODEL_FOLDER, "models", f"species_{species_idx}")
    model_files = sorted(f for f in os.listdir(model_dir) if f.endswith(".json"))

    probs = []
    for f in model_files:
        model = XGBClassifier()
        model.load_model(os.path.join(model_dir, f))
        probs.append(model.predict_proba(X)[:, 1])
    probs = np.stack(probs)  # (n_models, n_cells)

    out = pd.DataFrame({
        "eeacellcode": eeacellcodes, "species": species_name,
        "ensemble_prob": probs.mean(axis=0).astype(np.float32),
        "ensemble_std": probs.std(axis=0).astype(np.float32),
    })
    out.to_parquet(os.path.join(PRED_DIR, f"species_{species_idx}_predictions.parquet"))
    print(f"  [{species_idx}] {species_name}: {len(out)} cells")


def main():
    os.makedirs(PRED_DIR, exist_ok=True)
    qualifying = load_qualifying_species()
    eeacellcodes, X = load_tessera_features()
    print(f"{len(qualifying)} qualifying species, {X.shape[0]} cells")

    for _, row in qualifying.iterrows():
        predict_species(int(row["species_idx"]), str(row["species"]), X, eeacellcodes)


if __name__ == "__main__":
    main()
