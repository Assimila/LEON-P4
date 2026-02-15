"""
Bootstrap Ensemble XGBoost Pipeline for Species Presence Prediction

Usage:
    python bootstrap_ensemble.py <species_index> 

Example:
    python bootstrap_ensemble.py 0
"""
    
import sys
import os
import numpy as np
import pyarrow.parquet as pq
import pyarrow as pa
import pyarrow.compute as pc
import pandas as pd
from pathlib import Path
from sklearn.model_selection import train_test_split
from sklearn.metrics import brier_score_loss, log_loss, roc_auc_score, average_precision_score
from sklearn.calibration import calibration_curve
from sklearn.isotonic import IsotonicRegression
from scipy.special import expit, logit
from xgboost import XGBClassifier
import logging
from datetime import datetime

import pyprojroot
base_dir = pyprojroot.find_root(pyprojroot.has_dir(".git"))
scripts_path = os.path.join(base_dir,'scripts/')
sys.path.append(scripts_path)

import loadpaths
globals().update(loadpaths.loadpaths()) # paths
globals().update(loadpaths.loadvalues()) # useful values

# Configuration
N_BOOTSTRAPS = 1000
N_MODELS_TO_SAVE = 100  # Number of models to save for projections
TRAIN_SIZE = 0.85
VALIDATION_SIZE = 0.15  # For early stopping within training set
RANDOM_STATE_BASE = 42
CALIBRATE_MODELS = True  # Toggle post-hoc calibration


XGB_PARAMS = {
    'objective': 'binary:logistic',
    'eval_metric': 'logloss',
    
    # Tree structure - added regularization
    'max_depth': 4,  # Tree depth
    'min_child_weight': 3,  
    'gamma': 0.1,  # Minimum loss reduction required for split
    
    # Learning parameters
    'learning_rate': 0.05,  
    'n_estimators': 500,  # with early stopping
    
    # Sampling parameters
    'subsample': 0.8,
    'colsample_bytree': 0.8,
    'colsample_bylevel': 0.8,  # Additional feature sampling per level
    
    # Regularization
    'reg_alpha': 0.1,  # L1 regularization
    'reg_lambda': 1.0,  # L2 regularization
    
    # Other
    'random_state': 42,
    'n_jobs': 1,
    'tree_method': 'hist',
    'verbosity': 0
}


def setup_logging(species_idx, base_data):
    """Setup logging for the current species"""
    log_dir = os.path.join(base_data, 'results', 'logs')
    os.makedirs(log_dir, exist_ok=True)
    
    log_file = os.path.join(log_dir, f'species_{species_idx}.log')
    
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(levelname)s - %(message)s',
        handlers=[
            logging.FileHandler(log_file),
            logging.StreamHandler(sys.stdout)
        ]
    )
    return logging.getLogger(__name__)

def unpack_embeddings(arr,D=128):
    blocks = [] 
    for chunk in arr.iterchunks():
        lengths = pc.list_value_length(chunk)
        mask = pc.equal(lengths, D)
    
        if pc.any(mask).as_py():
            good = chunk.filter(mask)
    
            
            block = np.stack(good.to_pylist()).astype(np.float32)
            blocks.append(block)
    
    X = np.vstack(blocks)
    return X


def load_and_merge_data(base_data, data_folder, GBIF_FILE):
    """Load and merge Tessera and GBIF datasets"""
    logger = logging.getLogger(__name__)
    
    # Load Tessera data
    tessera_path = os.path.join(base_data, 'Tessera/NL/2021/NL_2021.parquet')
    logger.info(f"Loading Tessera data from: {tessera_path}")
    # load tessera and remove empty rows
    tessera_df = pd.read_parquet(tessera_path)
    mask = (tessera_df['mean'].notna())
    tessera_df = tessera_df[mask].reset_index(drop=True)

    # Load GBIF data
    gbif_path = os.path.join(data_folder, GBIF_FILE + "_baseline.csv")
    logger.info(f"Loading GBIF data from: {gbif_path}")
    gbif_df = pd.read_csv(gbif_path)
    
    # Rename CELLCODE to eeacellcode for consistency
    if 'CELLCODE' in tessera_df.columns:
        tessera_df = tessera_df.rename(columns={'CELLCODE': 'eeacellcode'})
    
    # Unpack the 'mean' column into 128 features (e1, ..., e128)
    logger.info("Unpacking 'mean' column into features e1-e128")
    mean_arrays = np.array(tessera_df['mean'].tolist())
    feature_names = [f'e{i+1}' for i in range(mean_arrays.shape[1])]
    features_df = pd.DataFrame(mean_arrays, columns=feature_names)
    features_df['eeacellcode'] = tessera_df['eeacellcode'].values
    
    # Left join: gbif_baseline <- features
    logger.info("Merging datasets (left join on gbif_baseline)")
    merged_df = gbif_df.merge(features_df, on='eeacellcode', how='left')
    
    # Check for missing values after merge
    missing_count = merged_df[feature_names].isnull().any(axis=1).sum()
    if missing_count > 0:
        logger.warning(f"Found {missing_count} rows with missing features after merge. Dropping these rows.")
        merged_df = merged_df.dropna(subset=feature_names)
    
    logger.info(f"Merged dataset shape: {merged_df.shape}")
    return merged_df, feature_names


def get_species_list(gbif_df):
    """Extract list of species columns from GBIF dataframe"""
    # All columns except eeacellcode are species
    species_cols = [col for col in gbif_df.columns if col != 'eeacellcode']
    return species_cols


def check_species_validity(y, species_name, logger):
    """Check if species has enough positive samples"""
    n_positives = y.sum()
    n_total = len(y)
    prevalence = n_positives / n_total if n_total > 0 else 0
    
    logger.info(f"Species: {species_name}")
    logger.info(f"Total samples: {n_total}, Positives: {n_positives}, Prevalence: {prevalence:.4f}")
    
    # Exclude species with too few positives
    if n_positives < 5:
        logger.warning(f"Species {species_name} has only {n_positives} positive samples. Skipping.")
        return False
    
    if n_positives == n_total:
        logger.warning(f"Species {species_name} has all positive samples. Skipping.")
        return False
    
    return True


def calculate_scale_pos_weight(y_train, prevalence, logger=None):
    """
    Calculate scale_pos_weight 
    """
    n_positives = y_train.sum()
    n_negatives = len(y_train) - n_positives
    
    # Exact ratio
    exact_ratio = n_negatives / n_positives if n_positives > 0 else 1.0
    
    
    if prevalence < 0.05:  # Less than 5% positive
        scale_pos_weight = np.sqrt(exact_ratio)
        if logger:
            logger.info(f"Low prevalence ({prevalence:.4f}) - using sqrt adjustment: {scale_pos_weight:.4f} (vs exact: {exact_ratio:.4f})")
    elif prevalence < 0.10:  # Less than 10% positive
        scale_pos_weight = exact_ratio ** 0.75  # Compromise between sqrt and exact
        if logger:
            logger.info(f"Medium-low prevalence ({prevalence:.4f}) - using 0.75 power adjustment: {scale_pos_weight:.4f}")
    else:
        scale_pos_weight = exact_ratio
        if logger:
            logger.info(f"Reasonable prevalence ({prevalence:.4f}) - using exact ratio: {scale_pos_weight:.4f}")
    
    return scale_pos_weight


def run_bootstrap_ensemble(merged_df, species_name, feature_names, species_idx, logger):
    """Run bootstrap ensemble for a single species"""
    
    # Extract features and target
    X = merged_df[feature_names].values
    y = merged_df[species_name].values
    eeacellcodes = merged_df['eeacellcode'].values
    
    # Check species validity
    if not check_species_validity(y, species_name, logger):
        return None
    
    # Calculate prevalence for scale_pos_weight strategy
    n_positives = y.sum()
    n_negatives = len(y) - n_positives
    prevalence = n_positives / len(y)
    
    # Storage for results
    metrics_records = []
    all_predictions = np.zeros((len(y), N_BOOTSTRAPS))
    all_models = []  # Store all models temporarily
    
    # Run bootstrap iterations
    for bootstrap_id in range(N_BOOTSTRAPS):
        # Generate random seed for this bootstrap
        random_seed = RANDOM_STATE_BASE + species_idx * 1000 + bootstrap_id
        
        # Split data into train and test
        X_train, X_test, y_train, y_test, idx_train, idx_test = train_test_split(
            X, y, np.arange(len(y)),
            train_size=TRAIN_SIZE,
            random_state=random_seed,
            stratify=y
        )
        
        # Further split training into fit and validation for early stopping
        X_train_fit, X_val, y_train_fit, y_val = train_test_split(
            X_train, y_train,
            test_size=VALIDATION_SIZE,
            random_state=random_seed,
            stratify=y_train
        )
        
        # Calculate conservative scale_pos_weight
        scale_pos_weight = calculate_scale_pos_weight(y_train_fit, prevalence, logger if bootstrap_id == 0 else None)
        
        # Update XGBoost params
        xgb_params_updated = XGB_PARAMS.copy()
        xgb_params_updated['scale_pos_weight'] = scale_pos_weight
        xgb_params_updated['random_state'] = random_seed  # Different seed per bootstrap
        xgb_params_updated['early_stopping_rounds'] = 50
        
        # Train model with early stopping
        model = XGBClassifier(**xgb_params_updated)
        model.fit(
            X_train_fit, y_train_fit,
            eval_set=[(X_val, y_val)],
            verbose=False
        )
        
        # Optional: Calibrate the model for better probability estimates
        if CALIBRATE_MODELS:
            # Fit calibrator on validation set
            # Use isotonic regression for calibration, falls back to sigmoid if not enough data
            calibration_method = 'isotonic' if len(y_val) > 1000 else 'sigmoid'
            
            # Save original predict_proba method before replacing it
            original_predict_proba = model.predict_proba
            
            # Get predictions from base model
            base_predictions = original_predict_proba(X_val)[:, 1]
            
            # Fit calibration on validation set
            from sklearn.calibration import calibration_curve
            from sklearn.isotonic import IsotonicRegression
            from scipy.special import expit, logit
            
            if calibration_method == 'isotonic':
                calibrator = IsotonicRegression(out_of_bounds='clip')
                calibrator.fit(base_predictions, y_val)
                
                # Create prediction function with reference to original method
                def predict_proba_calibrated(X):
                    base_probs = original_predict_proba(X)[:, 1]
                    calibrated_probs = calibrator.predict(base_probs)
                    # Clip to [0, 1] to handle numerical precision issues
                    calibrated_probs = np.clip(calibrated_probs, 0.0, 1.0)
                    return np.column_stack([1 - calibrated_probs, calibrated_probs])
                
                # Replace the predict_proba method
                model.predict_proba = predict_proba_calibrated
                prediction_model = model
            else:
                # Sigmoid calibration
                from sklearn.linear_model import LogisticRegression
                calibrator = LogisticRegression()
                calibrator.fit(base_predictions.reshape(-1, 1), y_val)
                
                def predict_proba_calibrated(X):
                    base_probs = original_predict_proba(X)[:, 1]
                    calibrated_probs = calibrator.predict_proba(base_probs.reshape(-1, 1))[:, 1]
                    # Clip to [0, 1] to handle numerical precision issues
                    calibrated_probs = np.clip(calibrated_probs, 0.0, 1.0)
                    return np.column_stack([1 - calibrated_probs, calibrated_probs])
                
                model.predict_proba = predict_proba_calibrated
                prediction_model = model
        else:
            prediction_model = model
        
        # Predict on test set
        y_pred_proba = prediction_model.predict_proba(X_test)[:, 1]
        
        # Calculate metrics on test set
        brier = brier_score_loss(y_test, y_pred_proba)
        logloss = log_loss(y_test, y_pred_proba)
        auc_roc = roc_auc_score(y_test, y_pred_proba)
        auc_pr = average_precision_score(y_test, y_pred_proba)
        
        # Store predictions for ensemble (full dataset)
        y_pred_full = prediction_model.predict_proba(X)[:, 1]
        all_predictions[:, bootstrap_id] = y_pred_full
        
        # Store the model for potential saving
        all_models.append({
            'bootstrap_id': bootstrap_id,
            'model': model,  # Store the base XGBoost model (before calibration wrapper)
            'calibrator': calibrator if CALIBRATE_MODELS else None,
            'calibration_method': calibration_method if CALIBRATE_MODELS else None,
            'brier_score': brier
        })
        
        # Record metrics
        metrics_records.append({
            'species': species_name,
            'species_idx': species_idx,
            'bootstrap_id': bootstrap_id,
            'brier_score': brier,
            'log_loss': logloss,
            'auc_roc': auc_roc,
            'auc_pr': auc_pr,
            'n_train': len(y_train_fit),
            'n_val': len(y_val),
            'n_test': len(y_test),
            'n_positives_train': int(y_train_fit.sum()),
            'n_positives_val': int(y_val.sum()),
            'n_positives_test': int(y_test.sum()),
            'pos_rate_train': float(y_train_fit.mean()),
            'pos_rate_val': float(y_val.mean()),
            'pos_rate_test': float(y_test.mean()),
            'scale_pos_weight': scale_pos_weight,
            'calibrated': CALIBRATE_MODELS,
            'n_estimators_used': model.best_iteration if hasattr(model, 'best_iteration') else XGB_PARAMS['n_estimators'],
            'random_seed': random_seed
        })
        
        if (bootstrap_id + 1) % 100 == 0:
            logger.info(f"Completed bootstrap {bootstrap_id + 1}/{N_BOOTSTRAPS} - Recent Brier: {brier:.4f}")
    
    # Create metrics dataframe
    metrics_df = pd.DataFrame(metrics_records)
    
    # Create predictions dataframe
    ensemble_mean = all_predictions.mean(axis=1)
    ensemble_std = all_predictions.std(axis=1)
    
    predictions_data = {
        'eeacellcode': eeacellcodes,
        'species': species_name,
        'actual_presence': y.astype(int),
        'ensemble_prob': ensemble_mean,
        'ensemble_std': ensemble_std
    }
    
    # Add individual predictions
    for i in range(N_BOOTSTRAPS):
        predictions_data[f'pred_{i}'] = all_predictions[:, i]
    
    predictions_df = pd.DataFrame(predictions_data)
    
    # Calculate naive Brier score (predicting prevalence for all samples)
    naive_brier = brier_score_loss(y, np.full(len(y), prevalence))
    
    # Calculate ensemble Brier score
    ensemble_brier = brier_score_loss(y, ensemble_mean)
    
    # Create summary statistics
    summary_data = {
        'species': species_name,
        'species_idx': species_idx,
        'mean_brier': metrics_df['brier_score'].mean(),
        'std_brier': metrics_df['brier_score'].std(),
        'median_brier': metrics_df['brier_score'].median(),
        'mean_logloss': metrics_df['log_loss'].mean(),
        'std_logloss': metrics_df['log_loss'].std(),
        'mean_auc_roc': metrics_df['auc_roc'].mean(),
        'std_auc_roc': metrics_df['auc_roc'].std(),
        'median_auc_roc': metrics_df['auc_roc'].median(),
        'mean_auc_pr': metrics_df['auc_pr'].mean(),
        'std_auc_pr': metrics_df['auc_pr'].std(),
        'median_auc_pr': metrics_df['auc_pr'].median(),
        'ensemble_auc_pr': average_precision_score(y, ensemble_mean),
        'ensemble_brier': ensemble_brier,
        'naive_brier': naive_brier,
        'brier_improvement': naive_brier - ensemble_brier,
        'mean_n_estimators': metrics_df['n_estimators_used'].mean(),
        'n_total_samples': len(y),
        'n_positives': int(n_positives),
        'prevalence': float(prevalence),
        'calibrated': CALIBRATE_MODELS
    }
    summary_df = pd.DataFrame([summary_data])
        
    # Select random sample of models to save
    np.random.seed(RANDOM_STATE_BASE + species_idx)
    n_to_save = min(N_MODELS_TO_SAVE, N_BOOTSTRAPS)
    selected_indices = np.random.choice(N_BOOTSTRAPS, size=n_to_save, replace=False)
    selected_models = [all_models[i] for i in selected_indices]
    
    logger.info(f"Selected {n_to_save} random models to save (indices: {sorted(selected_indices[:10])}...)")
    
    return {
        'metrics': metrics_df,
        'predictions': predictions_df,
        'summary': summary_df,
        'models': selected_models  # List of selected model dictionaries
    }


def save_results(species_idx, results, output_folder):
    """Save results to parquet files"""
    logger = logging.getLogger(__name__)
        
    if results is None:
        logger.warning(f"No results to save for species index {species_idx}")
        return
    
    # Create day-of-year folder
    doy = datetime.now().strftime('%j')  # Day of year (001-366)
    doy_folder = os.path.join(output_folder, f'models_{doy}')
    
    # Create output directories inside doy folder
    metrics_dir = os.path.join(doy_folder, 'metrics')
    predictions_dir = os.path.join(doy_folder, 'predictions')
    summary_dir = os.path.join(doy_folder, 'summary')
    models_dir = os.path.join(doy_folder, 'models')  # New directory for saved models
    
    for dir_path in [metrics_dir, predictions_dir, summary_dir, models_dir]:
        os.makedirs(dir_path, exist_ok=True)
    
    # Write README.md with model configuration (only once)
    readme_path = os.path.join(doy_folder, 'README.md')
    if not os.path.exists(readme_path):
        with open(readme_path, 'w') as f:
            f.write(f"""# Bootstrap Ensemble Model Configuration

Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}

## Configuration
```python
N_BOOTSTRAPS = {N_BOOTSTRAPS}
TRAIN_SIZE = {TRAIN_SIZE}
VALIDATION_SIZE = {VALIDATION_SIZE}
RANDOM_STATE_BASE = {RANDOM_STATE_BASE}
CALIBRATE_MODELS = {CALIBRATE_MODELS}
OBSERVATION_YEAR = 2021
```

## XGBoost Parameters
```python
XGB_PARAMS = {{
    'objective': '{XGB_PARAMS['objective']}',
    'eval_metric': '{XGB_PARAMS['eval_metric']}',
    'max_depth': {XGB_PARAMS['max_depth']},
    'min_child_weight': {XGB_PARAMS['min_child_weight']},
    'gamma': {XGB_PARAMS['gamma']},
    'learning_rate': {XGB_PARAMS['learning_rate']},
    'n_estimators': {XGB_PARAMS['n_estimators']},
    'subsample': {XGB_PARAMS['subsample']},
    'colsample_bytree': {XGB_PARAMS['colsample_bytree']},
    'colsample_bylevel': {XGB_PARAMS['colsample_bylevel']},
    'reg_alpha': {XGB_PARAMS['reg_alpha']},
    'reg_lambda': {XGB_PARAMS['reg_lambda']},
    'random_state': {XGB_PARAMS['random_state']},
    'n_jobs': {XGB_PARAMS['n_jobs']},
    'tree_method': '{XGB_PARAMS['tree_method']}',
    'verbosity': {XGB_PARAMS['verbosity']}
}}
```

## Training Strategy
- Early stopping: 50 rounds
- Calibration method: isotonic (>1000 samples) or sigmoid (≤1000 samples)
- Scale pos weight: Conservative adjustment based on prevalence
  - <5% prevalence: sqrt(n_neg/n_pos)
  - <10% prevalence: (n_neg/n_pos)^0.75
  - ≥10% prevalence: n_neg/n_pos
""")
    
    for dir_path in [metrics_dir, predictions_dir, summary_dir]:
        os.makedirs(dir_path, exist_ok=True)
    
    # Save metrics
    metrics_path = os.path.join(metrics_dir, f'species_{species_idx}_metrics.parquet')
    if not os.path.exists(metrics_path):
        results['metrics'].to_parquet(metrics_path, compression='snappy', index=False)

    
    # Save predictions
    predictions_path = os.path.join(predictions_dir, f'species_{species_idx}_predictions.parquet')
    if not os.path.exists(predictions_path):
        results['predictions'].to_parquet(predictions_path, compression='snappy', index=False)

    
    # Save summary
    summary_path = os.path.join(summary_dir, f'species_{species_idx}_summary.parquet')
    if not os.path.exists(summary_path):
        results['summary'].to_parquet(summary_path, compression='snappy', index=False)

    
    # Save models
    models_species_dir = os.path.join(models_dir, f'species_{species_idx}')
    os.makedirs(models_species_dir, exist_ok=True)
    
    import pickle
    for model_info in results['models']:
        bootstrap_id = model_info['bootstrap_id']
        model_path = os.path.join(models_species_dir, f'model_bootstrap_{bootstrap_id}.json')
        calibrator_path = os.path.join(models_species_dir, f'calibrator_bootstrap_{bootstrap_id}.pkl')
        
        if not os.path.exists(model_path):
            # Save XGBoost model in JSON format (portable, human-readable)
            model_info['model'].save_model(model_path)
            
            # Save calibrator if it exists
            if model_info['calibrator'] is not None:
                with open(calibrator_path, 'wb') as f:
                    pickle.dump({
                        'calibrator': model_info['calibrator'],
                        'method': model_info['calibration_method']
                    }, f)
            
            if (model_info == results['models'][0]) or (bootstrap_id % 10 == 0):
                logger.info(f"Saved model for bootstrap {bootstrap_id}")
    


def main():
    """Main execution function"""
    
    # Parse command line arguments
    if len(sys.argv) != 2:
        print("Usage: python bootstrap_ensemble.py <species_index>")
        print("Example: python bootstrap_ensemble.py 0")
        sys.exit(1)

    # load species
    species_idx = int(sys.argv[1])
    
    # Setup logging
    logger = setup_logging(species_idx, base_data)
    logger.info("="*80)
    logger.info(f"Starting bootstrap ensemble for species index: {species_idx}")
    logger.info(f"Configuration:")
    logger.info(f"  - N_BOOTSTRAPS: {N_BOOTSTRAPS}")
    logger.info(f"  - CALIBRATE_MODELS: {CALIBRATE_MODELS}")
    logger.info(f"  - Max depth: {XGB_PARAMS['max_depth']}")
    logger.info(f"  - Learning rate: {XGB_PARAMS['learning_rate']}")
    logger.info(f"  - Max estimators: {XGB_PARAMS['n_estimators']}")
    logger.info(f"Base data path: {base_data}")
    logger.info(f"GBIF data folder: {data_folder}")
    logger.info(f"GBIF file: {GBIF_FILE}")
    logger.info("="*80)
    
    try:
        # Load and merge data
        merged_df, feature_names = load_and_merge_data(base_data, data_folder, GBIF_FILE)
        
        # Get species list
        species_list = get_species_list(merged_df)
        logger.info(f"Total number of species: {len(species_list)}")
        
        # Check species index validity
        if species_idx >= len(species_list):
            logger.error(f"Species index {species_idx} out of range (max: {len(species_list)-1})")
            sys.exit(1)
        
        species_name = species_list[species_idx]
        logger.info(f"Processing species: {species_name}")
        
        # Run bootstrap ensemble
        start_time = datetime.now()
        results = run_bootstrap_ensemble(merged_df, species_name, feature_names, species_idx, logger)
        end_time = datetime.now()
        
        # Save results
        save_results(species_idx, results, wip_folder)
    
        
    except Exception as e:
        logger.error(f"Error processing species {species_idx}: {str(e)}", exc_info=True)
        sys.exit(1)


if __name__ == "__main__":
    main()