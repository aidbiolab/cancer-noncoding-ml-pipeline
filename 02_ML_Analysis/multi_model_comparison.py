#!/usr/bin/env python3
"""
Multi-model comparison for cancer noncoding genomic matrix.
Reproduces Random Forest, Gradient Boosting, XGBoost, LightGBM, Elastic Net, and MLP
on the same tasks used in the classroom pipeline.

Created by Fabian Tobar-Tosse
Pontificia Universidad Javeriana Cali
Aidbio - Bionformatics and Data Science Solutions
ftobar@javerianacali.edu.co
"""

import os
import warnings
import numpy as np
import pandas as pd

from sklearn.model_selection import train_test_split
from sklearn.ensemble import (
    RandomForestRegressor, RandomForestClassifier,
    GradientBoostingRegressor, GradientBoostingClassifier
)
from sklearn.linear_model import ElasticNet, LogisticRegression
from sklearn.neural_network import MLPRegressor, MLPClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import r2_score, mean_absolute_error, accuracy_score, roc_auc_score

warnings.filterwarnings("ignore")

# Try optional libraries
try:
    from xgboost import XGBRegressor, XGBClassifier
    HAS_XGB = True
except ImportError:
    HAS_XGB = False

try:
    from lightgbm import LGBMRegressor, LGBMClassifier
    HAS_LGB = True
except ImportError:
    HAS_LGB = False


# =============================================================================
# 1. DATA LOADING AND PREPROCESSING
# =============================================================================

def load_matrix(path="data_matrix.csv"):
    """Load the genomic annotation matrix."""
    print(f"Loading matrix from: {path}")
    df = pd.read_csv(path, index_col=1)
    print(f"Loaded shape: {df.shape}")
    return df


def preprocess(df):
    """Apply the same minimal feature engineering used in the original pipeline."""
    excluded = ["START", "END", "CODING", "cUP", "cDW"]
    df_p = df.drop(columns=[c for c in excluded if c in df.columns]).copy()

    # Average Alu density
    alu_cols = [c for c in df_p.columns if "Alu" in c]
    df_p["ALU_AVG"] = df_p[alu_cols].mean(axis=1)

    # Average exon size
    df_p["SIZE-END"] = df_p["SIZE"] / df_p["nEXONS"].replace(0, np.nan)

    return df_p


# =============================================================================
# 2. MODEL FACTORIES
# =============================================================================

def get_regression_models():
    """Return dictionary of regression models."""
    models = {
        "Random Forest": RandomForestRegressor(n_estimators=300, max_depth=12, random_state=42),
        "Gradient Boosting": GradientBoostingRegressor(n_estimators=300, max_depth=5, random_state=42),
        "Elastic Net": ElasticNet(alpha=0.05, random_state=42),
        "MLP": MLPRegressor(hidden_layer_sizes=(64, 32), max_iter=500, random_state=42),
    }
    if HAS_XGB:
        models["XGBoost"] = XGBRegressor(
            n_estimators=300, max_depth=6, learning_rate=0.05,
            random_state=42, verbosity=0
        )
    if HAS_LGB:
        models["LightGBM"] = LGBMRegressor(
            n_estimators=300, max_depth=6, learning_rate=0.05,
            random_state=42, verbose=-1
        )
    return models


def get_classification_models(y_train):
    """Return dictionary of classification models (with class balancing)."""
    models = {
        "Random Forest": RandomForestClassifier(
            n_estimators=300, max_depth=12, random_state=42, class_weight="balanced"
        ),
        "Gradient Boosting": GradientBoostingClassifier(
            n_estimators=300, max_depth=5, random_state=42
        ),
        "Logistic Regression": LogisticRegression(
            max_iter=1000, class_weight="balanced", random_state=42
        ),
        "MLP": MLPClassifier(hidden_layer_sizes=(64, 32), max_iter=500, random_state=42),
    }
    if HAS_XGB:
        scale = len(y_train[y_train == 0]) / max(1, len(y_train[y_train == 1]))
        models["XGBoost"] = XGBClassifier(
            n_estimators=300, max_depth=6, learning_rate=0.05,
            random_state=42, verbosity=0, scale_pos_weight=scale
        )
    if HAS_LGB:
        models["LightGBM"] = LGBMClassifier(
            n_estimators=300, max_depth=6, learning_rate=0.05,
            random_state=42, verbose=-1, class_weight="balanced"
        )
    return models


# =============================================================================
# 3. TASK RUNNERS
# =============================================================================

def run_regression(name, X, y, models):
    """Train and evaluate regression models on one target."""
    print(f"\n=== {name} (regression) ===")
    X_s = StandardScaler().fit_transform(X)
    X_tr, X_te, y_tr, y_te = train_test_split(X_s, y, test_size=0.2, random_state=42)

    for model_name, model in models.items():
        model.fit(X_tr, y_tr)
        pred = model.predict(X_te)
        r2 = r2_score(y_te, pred)
        mae = mean_absolute_error(y_te, pred)
        print(f"{model_name:20s}  R2={r2:.3f}  MAE={mae:.2f}")


def run_classification(name, X, y, models):
    """Train and evaluate classification models on one target."""
    print(f"\n=== {name} (classification) ===")
    X_tr, X_te, y_tr, y_te = train_test_split(
        X, y, test_size=0.3, random_state=42, stratify=y
    )

    for model_name, model in models.items():
        model.fit(X_tr, y_tr)
        pred = model.predict(X_te)
        proba = model.predict_proba(X_te)[:, 1] if hasattr(model, "predict_proba") else None
        acc = accuracy_score(y_te, pred)
        auc = roc_auc_score(y_te, proba) if proba is not None else np.nan
        print(f"{model_name:20s}  Acc={acc:.3f}  AUC={auc:.3f}")


# =============================================================================
# 4. MAIN ORCHESTRATOR
# =============================================================================

def main():
    # Load and preprocess
    df = load_matrix("data_matrix.csv")
    df_p = preprocess(df)

    # ----- Mutational load -----
    cols_mut = ["C_UniProtVariants", "SIZE", "nEXONS", "U_RecomAvg", "SIZE-END", "ALU_AVG", "U_DNase"]
    data_mut = df_p[cols_mut].dropna()
    X_mut = data_mut.drop("C_UniProtVariants", axis=1)
    y_mut = data_mut["C_UniProtVariants"]
    run_regression("MUTATIONAL LOAD", X_mut, y_mut, get_regression_models())

    # ----- Expression -----
    cols_exp = ["C_MaxExp", "SIZE", "nEXONS", "U_cpg", "D_jTF", "ALU_AVG", "C_hmc"]
    data_exp = df_p[cols_exp].dropna()
    X_exp = data_exp.drop("C_MaxExp", axis=1)
    y_exp = data_exp["C_MaxExp"]
    run_regression("EXPRESSION", X_exp, y_exp, get_regression_models())

    # ----- Pleiotropy (Shared vs Single) -----
    df_p["IS_SHARED"] = df_p["DUPGENES"].apply(
        lambda x: 1 if isinstance(x, str) and len(str(x)) > 1 else 0
    )
    feat_pleio = ["SIZE", "nEXONS", "ALU_AVG", "U_DNase", "D_jTF", "D_DNase", "C_hmc"]
    data_ple = df_p[feat_pleio + ["IS_SHARED"]].dropna()
    X_ple = data_ple[feat_pleio]
    y_ple = data_ple["IS_SHARED"]
    run_classification("PLEIOTROPY", X_ple, y_ple, get_classification_models(y_ple))


if __name__ == "__main__":
    main()