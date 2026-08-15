"""
Train and compare Random Forest, XGBoost, LightGBM, and a small MLP classifier.

Inputs:
    - data/processed/brca_integrated_v1.parquet filtered to data/processed/selected_features.json
    - config/config.yaml (hardware.tier)

Outputs:
    - models/best_classifier.joblib
    - models/metrics.json

Must implement:
    - 5-fold stratified CV for every model
    - Hyperparameter grid selected by HARDWARE_TIER (see Build Spec Section 7 tiered table)
    - tree_method='hist' for XGBoost
    - n_jobs read from config, never hardcoded to -1
    - Select best model by held-out AUC-ROC

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
import json
import time

import joblib
import matplotlib
import numpy as np
import pandas as pd
from lightgbm import LGBMClassifier
from pipeline_nav import announce_next
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    confusion_matrix,
    roc_auc_score,
    roc_curve,
)
from sklearn.model_selection import (
    GridSearchCV,
    StratifiedKFold,
    cross_val_predict,
)
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from xgboost import XGBClassifier

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import hardware_guard
from io_utils import load_config, read_json, read_parquet, resolve_path, write_json


def _metrics(y_true, probability, threshold=0.5):
    prediction = (probability >= threshold).astype("int8")
    tn, fp, fn, tp = confusion_matrix(y_true, prediction, labels=[0, 1]).ravel()
    return {
        "auc_roc": float(roc_auc_score(y_true, probability)),
        "accuracy": float(accuracy_score(y_true, prediction)),
        "balanced_accuracy": float(balanced_accuracy_score(y_true, prediction)),
        "sensitivity": float(tp / (tp + fn)) if tp + fn else 0.0,
        "specificity": float(tn / (tn + fp)) if tn + fp else 0.0,
        "threshold": float(threshold),
        "confusion_matrix": {"tn": int(tn), "fp": int(fp), "fn": int(fn), "tp": int(tp)},
    }


def _model_specs(cfg, y_train):
    tier = hardware_guard.current_tier(cfg)
    grids = cfg["phase3"]["classifier_grids"][tier]
    jobs = hardware_guard.n_jobs(cfg)
    seed = int(cfg["modeling"]["random_seed"])
    imbalance = float((y_train == 0).sum() / max((y_train == 1).sum(), 1))

    return {
        "random_forest": (
            Pipeline([
                ("imputer", SimpleImputer(strategy="median")),
                ("model", RandomForestClassifier(
                    class_weight="balanced_subsample", random_state=seed, n_jobs=jobs,
                )),
            ]),
            {
                "model__n_estimators": grids["random_forest"]["n_estimators"],
                "model__max_depth": grids["random_forest"]["max_depth"],
            },
        ),
        "xgboost": (
            Pipeline([
                ("imputer", SimpleImputer(strategy="median")),
                ("model", XGBClassifier(
                    tree_method="hist", eval_metric="logloss", learning_rate=0.05,
                    subsample=0.8, colsample_bytree=0.8, scale_pos_weight=imbalance,
                    random_state=seed, n_jobs=jobs,
                )),
            ]),
            {
                "model__n_estimators": grids["xgboost"]["n_estimators"],
                "model__max_depth": grids["xgboost"]["max_depth"],
            },
        ),
        "lightgbm": (
            Pipeline([
                ("imputer", SimpleImputer(strategy="median")),
                ("model", LGBMClassifier(
                    class_weight="balanced", learning_rate=0.05, random_state=seed,
                    n_jobs=jobs, verbosity=-1,
                )),
            ]),
            {
                "model__n_estimators": grids["lightgbm"]["n_estimators"],
                "model__num_leaves": grids["lightgbm"]["num_leaves"],
            },
        ),
        "mlp": (
            Pipeline([
                ("imputer", SimpleImputer(strategy="median")),
                ("scaler", StandardScaler()),
                ("model", MLPClassifier(
                    early_stopping=True, max_iter=200, alpha=0.001,
                    random_state=seed,
                )),
            ]),
            {
                "model__hidden_layer_sizes": [
                    tuple(value) for value in grids["mlp"]["hidden_layer_sizes"]
                ],
            },
        ),
    }


def main():
    cfg = load_config()
    hardware_guard.report(
        "phase3_train_classifiers: RF/XGBoost/LightGBM/MLP with 5-fold CV",
        est_ram_gb={"tier1_4gb": 2.5, "tier2_16gb": 5},
        est_minutes={"tier1_4gb": 12, "tier2_16gb": 6},
        cfg=cfg,
    )
    processed = resolve_path(cfg["paths"]["processed_dir"])
    results_dir = resolve_path(cfg["paths"]["results_dir"])
    models_dir = resolve_path(cfg["paths"]["models_dir"])
    models_dir.mkdir(parents=True, exist_ok=True)

    selected = read_json(processed / "selected_features.json")
    features = selected["features"]
    cap = int(cfg["modeling"]["feature_cap"])
    if selected["n_features"] != len(features) or len(features) > cap:
        raise ValueError("selected_features.json violates the configured hard feature cap")
    split = read_json(processed / "model_split.json")
    df = read_parquet(processed / "brca_integrated_v1.parquet")
    missing = [feature for feature in features if feature not in df.columns]
    if missing:
        raise ValueError(f"Selected features missing from integrated table: {missing[:10]}")

    indexed = df.set_index("patient_id")
    train_ids = split["train_patient_ids"]
    test_ids = split["test_patient_ids"]
    x_train = indexed.loc[train_ids, features]
    y_train = indexed.loc[train_ids, "metastasis_event"].astype("int8")
    x_test = indexed.loc[test_ids, features]
    y_test = indexed.loc[test_ids, "metastasis_event"].astype("int8")
    print(f"[phase3 train] train={len(x_train)} ({int(y_train.sum())} events), "
          f"held-out test={len(x_test)} ({int(y_test.sum())} events), features={len(features)}")

    seed = int(cfg["modeling"]["random_seed"])
    folds = int(cfg["modeling"]["cv_folds"])
    cv = StratifiedKFold(n_splits=folds, shuffle=True, random_state=seed)
    fitted = {}
    comparison = {}
    roc_data = {}

    for name, (estimator, grid) in _model_specs(cfg, y_train.to_numpy()).items():
        started = time.time()
        search = GridSearchCV(
            estimator, grid, scoring="roc_auc", cv=cv, n_jobs=1,
            refit=True, error_score="raise", return_train_score=False,
        )
        search.fit(x_train, y_train)
        split_scores = [
            float(search.cv_results_[f"split{i}_test_score"][search.best_index_])
            for i in range(folds)
        ]
        test_probability = search.best_estimator_.predict_proba(x_test)[:, 1]
        comparison[name] = {
            "mean_cv_auc_roc": float(search.best_score_),
            "cv_auc_roc_folds": split_scores,
            "best_params": search.best_params_,
            "held_out_test_at_0_5": _metrics(y_test, test_probability, 0.5),
            "elapsed_seconds": round(time.time() - started, 2),
        }
        fitted[name] = search.best_estimator_
        roc_data[name] = (test_probability, *roc_curve(y_test, test_probability)[:2])
        print(f"[phase3 train] {name}: CV AUC={search.best_score_:.3f}, "
              f"test AUC={comparison[name]['held_out_test_at_0_5']['auc_roc']:.3f}, "
              f"{comparison[name]['elapsed_seconds']:.1f}s")

    # Model family is chosen using training CV only; the untouched test set never votes.
    best_name = max(comparison, key=lambda name: comparison[name]["mean_cv_auc_roc"])
    best = fitted[best_name]
    oof_probability = cross_val_predict(
        best, x_train, y_train, cv=cv, method="predict_proba", n_jobs=1
    )[:, 1]
    fpr, tpr, thresholds = roc_curve(y_train, oof_probability)
    finite = np.isfinite(thresholds)
    youden = np.where(finite, tpr - fpr, -np.inf)
    threshold = float(thresholds[int(np.argmax(youden))])
    test_probability = best.predict_proba(x_test)[:, 1]
    held_out = _metrics(y_test, test_probability, threshold)

    metrics = {
        "best_model": best_name,
        "selection_metric": "mean training 5-fold CV AUC-ROC",
        "cv_caveat": (
            "Phase 2 features were selected once on the full training partition before "
            "classifier CV; CV is for model-family comparison, while held-out test metrics "
            "are the unbiased performance estimate."
        ),
        "best_cv_auc_roc": comparison[best_name]["mean_cv_auc_roc"],
        "decision_threshold_from_training_oof_youden": threshold,
        "held_out_auc_roc": held_out["auc_roc"],
        "accuracy": held_out["accuracy"],
        "sensitivity": held_out["sensitivity"],
        "specificity": held_out["specificity"],
        "balanced_accuracy": held_out["balanced_accuracy"],
        "held_out_confusion_matrix": held_out["confusion_matrix"],
        "n_train": len(x_train),
        "n_held_out_test": len(x_test),
        "n_features": len(features),
        "hardware_tier": hardware_guard.current_tier(cfg),
        "models": comparison,
    }
    joblib.dump(best, models_dir / "best_classifier.joblib")
    write_json(features, models_dir / "feature_list.json")
    write_json(metrics, models_dir / "metrics.json")

    table = pd.DataFrame([
        {
            "model": name,
            "mean_cv_auc_roc": values["mean_cv_auc_roc"],
            "held_out_auc_roc": values["held_out_test_at_0_5"]["auc_roc"],
            "elapsed_seconds": values["elapsed_seconds"],
            "best_params": json.dumps(values["best_params"]),
        }
        for name, values in comparison.items()
    ]).sort_values("mean_cv_auc_roc", ascending=False)
    table_path = results_dir / "tables" / "classifier_comparison.csv"
    table_path.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(table_path, index=False)

    figures = results_dir / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(7, 6))
    for name, (probability, model_fpr, model_tpr) in roc_data.items():
        auc = roc_auc_score(y_test, probability)
        ax.plot(model_fpr, model_tpr, label=f"{name} (AUC={auc:.3f})")
    ax.plot([0, 1], [0, 1], "--", color="grey")
    ax.set_xlabel("False-positive rate")
    ax.set_ylabel("True-positive rate")
    ax.set_title("Untouched held-out test ROC curves")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(figures / "phase3_classifier_roc_heldout.png", dpi=200)
    plt.close(fig)

    print(f"[phase3 train] selected {best_name} by CV AUC; held-out AUC={held_out['auc_roc']:.3f}, "
          f"sensitivity={held_out['sensitivity']:.3f}, specificity={held_out['specificity']:.3f}")
    print(f"[phase3 train] model -> {models_dir / 'best_classifier.joblib'}")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        announce_next(__file__, succeeded=False)
        raise
    else:
        announce_next(__file__)
