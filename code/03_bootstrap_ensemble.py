"""
Part B - Bootstrap XGBoost ensemble for one species.

Trains N_BOOTSTRAPS gradient-boosted classifiers per species on an
independent stratified train/val/test split.  Species with AUC-ROC >= 0.7 (see summary output) are used in the  Part C impact-evaluation pipeline.

Usage:
    python 03_bootstrap_ensemble.py <species_index>
"""
import sys
import os
import numpy as np
import pandas as pd
from sklearn.model_selection import train_test_split
from sklearn.metrics import log_loss, roc_auc_score, average_precision_score
from xgboost import XGBClassifier

TESSERA_PATH = "NL_2021.parquet"           # output of 02_aggregate_tessera.py
GBIF_BASELINE_PATH = "GBIF_baseline.csv"   # Presence/pseudo-absence table obtained from GBIF
OUT_DIR = "models"                          # location for metrics/, predictions/, summary/, models/ 

N_BOOTSTRAPS = 1000
N_MODELS_TO_SAVE = 100
TRAIN_SIZE = 0.85
VALIDATION_SIZE = 0.15   #  for early stopping
RANDOM_STATE_BASE = 42

XGB_PARAMS = {
    "objective": "binary:logistic",
    "eval_metric": "logloss",
    "max_depth": 4,
    "min_child_weight": 3,
    "gamma": 0.1,
    "learning_rate": 0.05,
    "n_estimators": 500,
    "subsample": 0.8,
    "colsample_bytree": 0.8,
    "colsample_bylevel": 0.8,
    "reg_alpha": 0.1,
    "reg_lambda": 1.0,
    "n_jobs": 1,
    "tree_method": "hist",
    "verbosity": 0,
}


def load_and_merge_data():
    tessera_df = pd.read_parquet(TESSERA_PATH)
    tessera_df = tessera_df[tessera_df["mean"].notna()].reset_index(drop=True)
    tessera_df = tessera_df.rename(columns={"CELLCODE": "eeacellcode"})

    mean_arrays = np.array(tessera_df["mean"].tolist())
    feature_names = [f"e{i+1}" for i in range(mean_arrays.shape[1])]
    features_df = pd.DataFrame(mean_arrays, columns=feature_names)
    features_df["eeacellcode"] = tessera_df["eeacellcode"].values

    gbif_df = pd.read_csv(GBIF_BASELINE_PATH)
    merged_df = gbif_df.merge(features_df, on="eeacellcode", how="left")
    merged_df = merged_df.dropna(subset=feature_names)
    return merged_df, feature_names


def run_bootstrap_ensemble(merged_df, species_name, feature_names, species_idx):
    X = merged_df[feature_names].values
    y = merged_df[species_name].values
    eeacellcodes = merged_df["eeacellcode"].values

    # skip species with few observations
    n_positives = y.sum()
    if n_positives < 5 or n_positives == len(y):
        print(f"Species {species_name}: {n_positives} positives, skipping")
        return None

    metrics_records = []
    all_predictions = np.zeros((len(y), N_BOOTSTRAPS))
    all_models = []

    for b in range(N_BOOTSTRAPS):
        seed = RANDOM_STATE_BASE + species_idx * 1000 + b

        X_train, X_test, y_train, y_test = train_test_split(
            X, y, train_size=TRAIN_SIZE, random_state=seed, stratify=y
        )
        X_fit, X_val, y_fit, y_val = train_test_split(
            X_train, y_train, test_size=VALIDATION_SIZE, random_state=seed, stratify=y_train
        )

        model = XGBClassifier(**XGB_PARAMS, random_state=seed, early_stopping_rounds=50)
        model.fit(X_fit, y_fit, eval_set=[(X_val, y_val)], verbose=False)

        y_pred_test = model.predict_proba(X_test)[:, 1]
        all_predictions[:, b] = model.predict_proba(X)[:, 1]
        all_models.append({"bootstrap_id": b, "model": model})

        metrics_records.append({
            "species": species_name, "bootstrap_id": b,
            "brier_score": brier_score_loss(y_test, y_pred_test),
            "log_loss": log_loss(y_test, y_pred_test),
            "auc_roc": roc_auc_score(y_test, y_pred_test),
            "auc_pr": average_precision_score(y_test, y_pred_test),
            "n_estimators_used": getattr(model, "best_iteration", XGB_PARAMS["n_estimators"]),
        })

        if (b + 1) % 250 == 0:
            print(f"  {species_name}: {b+1}/{N_BOOTSTRAPS} bootstraps done")

    metrics_df = pd.DataFrame(metrics_records)
    ensemble_mean = all_predictions.mean(axis=1)
    ensemble_std = all_predictions.std(axis=1)

    predictions_df = pd.DataFrame({
        "eeacellcode": eeacellcodes, "species": species_name,
        "actual_presence": y.astype(int),
        "ensemble_prob": ensemble_mean, "ensemble_std": ensemble_std,
        **{f"pred_{i}": all_predictions[:, i] for i in range(N_BOOTSTRAPS)},
    })

    prevalence = n_positives / len(y)
    summary_df = pd.DataFrame([{
        "species": species_name, "species_idx": species_idx,
        "mean_auc_roc": metrics_df["auc_roc"].mean(), "std_auc_roc": metrics_df["auc_roc"].std(),
        "mean_auc_pr": metrics_df["auc_pr"].mean(),
        "n_total_samples": len(y), "n_positives": int(n_positives), "prevalence": float(prevalence),
    }])
    print(f"  {species_name}: mean AUC-ROC = {summary_df['mean_auc_roc'][0]:.3f}")

    # Randomly keep a subsample of fitted models for Part C predictions
    rng = np.random.default_rng(RANDOM_STATE_BASE + species_idx)
    keep = rng.choice(N_BOOTSTRAPS, size=min(N_MODELS_TO_SAVE, N_BOOTSTRAPS), replace=False)

    return {
        "metrics": metrics_df, "predictions": predictions_df, "summary": summary_df,
        "models": [all_models[i] for i in keep],
    }


def save_results(species_idx, results):
    for sub in ["metrics", "predictions", "summary", "models"]:
        os.makedirs(os.path.join(OUT_DIR, sub), exist_ok=True)

    results["metrics"].to_parquet(os.path.join(OUT_DIR, "metrics", f"species_{species_idx}_metrics.parquet"))
    results["predictions"].to_parquet(os.path.join(OUT_DIR, "predictions", f"species_{species_idx}_predictions.parquet"))
    results["summary"].to_parquet(os.path.join(OUT_DIR, "summary", f"species_{species_idx}_summary.parquet"))

    model_dir = os.path.join(OUT_DIR, "models", f"species_{species_idx}")
    os.makedirs(model_dir, exist_ok=True)
    for m in results["models"]:
        m["model"].save_model(os.path.join(model_dir, f"model_bootstrap_{m['bootstrap_id']}.json"))


def main():
    species_idx = int(sys.argv[1])
    merged_df, feature_names = load_and_merge_data()

    species_list = [c for c in merged_df.columns if c not in feature_names + ["eeacellcode"]]
    species_name = species_list[species_idx]

    results = run_bootstrap_ensemble(merged_df, species_name, feature_names, species_idx)
    if results is not None:
        save_results(species_idx, results)


if __name__ == "__main__":
    main()
