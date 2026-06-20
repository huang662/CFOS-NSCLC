#!/usr/bin/env python3
"""
cross_validation_framework.py — Cross-validation framework for CFOS-NSCLC.

Implements:
  a) 5-fold stratified cross-validation for Random Forest
  b) 5-fold stratified cross-validation for Logistic Regression
  c) 5-fold stratified cross-validation for XGBoost (if available)
  d) Cross-validation AUC mean ± SD output
  e) Learning curve analysis

Outputs: results/tables/TableS_cross_validation.csv
"""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_score, learning_curve
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
SEED = 42
N_FOLDS = 5

np.random.seed(SEED)


def load_data():
    """Load feature matrix and labels."""
    feat_path = TABLES / "cfos_features.tsv"
    patient_path = TABLES / "patient_support_multilevel.tsv"

    # Prefer patient table which has the label column
    if patient_path.exists():
        df = pd.read_csv(patient_path, sep="\t")
    elif feat_path.exists():
        df = pd.read_csv(feat_path, sep="\t")
    else:
        raise FileNotFoundError("No feature or patient table found")

    # Feature columns: A-E dimensions
    feature_candidates = ["A_structure", "B_expression", "C_tumor_specificity",
                          "D_functional", "E_knowledge"]
    feature_cols = [c for c in feature_candidates if c in df.columns]

    # Label: patient_present_exact (independent validation label)
    label_col = "patient_present_exact"
    if label_col not in df.columns:
        label_col = None
        for c in ["has_patient_support", "patient_overlap"]:
            if c in df.columns:
                label_col = c
                break

    if label_col is None:
        raise RuntimeError("No label column found")

    # Drop rows with missing features or labels
    valid = df[feature_cols + [label_col]].dropna()
    X = valid[feature_cols].values
    y = valid[label_col].values.astype(int)

    print(f"Data: {X.shape[0]} samples, {X.shape[1]} features, {y.sum()} positives")
    return X, y, feature_cols


def run_cv_models(X, y):
    """Run 5-fold CV for multiple models."""
    cv = StratifiedKFold(n_splits=N_FOLDS, shuffle=True, random_state=SEED)
    scaler = StandardScaler()

    models = {
        "RandomForest": RandomForestClassifier(
            n_estimators=200, max_depth=10, min_samples_leaf=5,
            random_state=SEED, class_weight="balanced", n_jobs=-1
        ),
        "LogisticRegression": LogisticRegression(
            penalty="l2", C=1.0, solver="liblinear",
            random_state=SEED, class_weight="balanced", max_iter=1000
        ),
    }

    # Try XGBoost if available
    try:
        from xgboost import XGBClassifier
        models["XGBoost"] = XGBClassifier(
            n_estimators=100, max_depth=4, learning_rate=0.1,
            random_state=SEED, scale_pos_weight=(len(y) - y.sum()) / max(y.sum(), 1),
            verbosity=0
        )
    except ImportError:
        print("XGBoost not available, skipping")

    results = []

    for model_name, model in models.items():
        print(f"\n--- {model_name} ---")
        X_scaled = scaler.fit_transform(X) if model_name == "LogisticRegression" else X

        fold_aucs = []
        fold_aps = []
        for fold, (train_idx, val_idx) in enumerate(cv.split(X, y)):
            X_train, X_val = X_scaled[train_idx], X_scaled[val_idx]
            y_train, y_val = y[train_idx], y[val_idx]

            model.fit(X_train, y_train)

            if hasattr(model, "predict_proba"):
                y_pred = model.predict_proba(X_val)[:, 1]
            else:
                y_pred = model.decision_function(X_val)

            auc = roc_auc_score(y_val, y_pred)
            ap = average_precision_score(y_val, y_pred)
            fold_aucs.append(auc)
            fold_aps.append(ap)

            results.append({
                "model": model_name,
                "fold": fold + 1,
                "train_auc": np.nan,
                "val_auc": auc,
                "train_ap": np.nan,
                "val_ap": ap,
                "notes": f"fold {fold+1}/{N_FOLDS}"
            })

        # Mean ± SD row
        results.append({
            "model": model_name,
            "fold": "mean",
            "train_auc": np.nan,
            "val_auc": np.mean(fold_aucs),
            "train_ap": np.nan,
            "val_ap": np.mean(fold_aps),
            "notes": f"mean AUC={np.mean(fold_aucs):.4f}±{np.std(fold_aucs, ddof=1):.4f}, AP={np.mean(fold_aps):.4f}±{np.std(fold_aps, ddof=1):.4f}"
        })

        print(f"  CV AUC: {np.mean(fold_aucs):.4f} ± {np.std(fold_aucs, ddof=1):.4f}")
        print(f"  CV AP:  {np.mean(fold_aps):.4f} ± {np.std(fold_aps, ddof=1):.4f}")

    return results


def learning_curve_analysis(X, y):
    """Generate learning curve data for the primary Random Forest model."""
    print("\n--- Learning Curve Analysis (Random Forest) ---")
    model = RandomForestClassifier(
        n_estimators=200, max_depth=10, min_samples_leaf=5,
        random_state=SEED, class_weight="balanced", n_jobs=-1
    )
    train_sizes = np.linspace(0.1, 1.0, 10)
    train_sizes_abs, train_scores, val_scores = learning_curve(
        model, X, y, train_sizes=train_sizes, cv=5,
        scoring="roc_auc", random_state=SEED, n_jobs=-1
    )

    results = []
    for i, size in enumerate(train_sizes_abs):
        results.append({
            "model": "RandomForest_learning_curve",
            "fold": f"n={size}",
            "train_auc": np.mean(train_scores[i]),
            "val_auc": np.mean(val_scores[i]),
            "train_ap": np.nan,
            "val_ap": np.nan,
            "notes": f"train_size={size}, train_auc_sd={np.std(train_scores[i], ddof=1):.4f}, val_auc_sd={np.std(val_scores[i], ddof=1):.4f}"
        })
        print(f"  n={size:4d}: train AUC={np.mean(train_scores[i]):.4f}±{np.std(train_scores[i], ddof=1):.4f}, "
              f"val AUC={np.mean(val_scores[i]):.4f}±{np.std(val_scores[i], ddof=1):.4f}")

    return results


def main():
    print("=" * 70)
    print("CFOS-NSCLC Cross-Validation Framework")
    print("=" * 70)

    X, y, feature_cols = load_data()

    # Run CV models
    cv_results = run_cv_models(X, y)

    # Learning curve
    lc_results = learning_curve_analysis(X, y)

    # Combine and save
    all_results = cv_results + lc_results
    out_df = pd.DataFrame(all_results)
    out_path = TABLES / "TableS_cross_validation.csv"
    out_df.to_csv(out_path, index=False)
    print(f"\nResults saved to: {out_path}")
    print(f"Total rows: {len(all_results)}")
    print("=" * 70)


if __name__ == "__main__":
    main()
