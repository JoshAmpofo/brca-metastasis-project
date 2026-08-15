"""
Model time-to-metastasis using Kaplan-Meier and Cox Proportional Hazards.

Inputs:
    - data/processed/brca_integrated_v1.parquet filtered to data/processed/selected_features.json
    - time_to_event / metastasis_event columns

Outputs:
    - models/cox_model.joblib
    - KM figures stratified by CNV-burden tertile and subtype
    - concordance index appended to models/metrics.json

Must implement:
    - lifelines.KaplanMeierFitter
    - lifelines.CoxPHFitter

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
from pipeline_nav import announce_next  # noqa: E402

import joblib  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from lifelines import CoxPHFitter, KaplanMeierFitter  # noqa: E402
from lifelines.utils import concordance_index  # noqa: E402

from io_utils import load_config, read_json, read_parquet, resolve_path, write_json  # noqa: E402


def _fit_preprocessing(frame: pd.DataFrame):
    medians = frame.median().fillna(0.0)
    filled = frame.fillna(medians)
    means = filled.mean()
    stds = filled.std().replace(0, 1).fillna(1)
    return (filled - means) / stds, medians, means, stds


def _transform(frame: pd.DataFrame, medians, means, stds):
    return (frame.fillna(medians) - means) / stds


def _plot_km(df: pd.DataFrame, group_column: str, title: str, path) -> None:
    fig, ax = plt.subplots(figsize=(8, 6))
    kmf = KaplanMeierFitter()
    for group, part in df.groupby(group_column, observed=True):
        if len(part) < 10:
            continue
        kmf.fit(part["time_to_event"], part["metastasis_event"], label=f"{group} (n={len(part)})")
        kmf.plot_survival_function(ax=ax, ci_show=False)
    ax.set_title(title)
    ax.set_xlabel("Days")
    ax.set_ylabel("Disease-free survival probability")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main():
    cfg = load_config()
    processed = resolve_path(cfg["paths"]["processed_dir"])
    results_dir = resolve_path(cfg["paths"]["results_dir"])
    models_dir = resolve_path(cfg["paths"]["models_dir"])
    models_dir.mkdir(parents=True, exist_ok=True)
    figures = results_dir / "figures"
    tables = results_dir / "tables"
    figures.mkdir(parents=True, exist_ok=True)
    tables.mkdir(parents=True, exist_ok=True)

    df = read_parquet(processed / "brca_integrated_v1.parquet")
    selected = read_json(processed / "selected_features.json")["features"]
    limit = min(int(cfg.get("phase3", {}).get("cox_feature_limit", 50)), len(selected))
    features = selected[:limit]
    split = read_json(processed / "model_split.json")
    indexed = df.set_index("patient_id")
    train = indexed.loc[split["train_patient_ids"]]
    test = indexed.loc[split["test_patient_ids"]]

    x_train, medians, means, stds = _fit_preprocessing(train[features])
    train_cox = x_train.copy()
    train_cox["time_to_event"] = train["time_to_event"].to_numpy()
    train_cox["metastasis_event"] = train["metastasis_event"].to_numpy()
    evaluation_model = CoxPHFitter(penalizer=0.5, l1_ratio=0.1)
    evaluation_model.fit(
        train_cox, duration_col="time_to_event", event_col="metastasis_event",
        show_progress=False,
    )

    x_test = _transform(test[features], medians, means, stds)
    risk = evaluation_model.predict_partial_hazard(x_test)
    held_out_cindex = float(concordance_index(
        test["time_to_event"], -risk.to_numpy(), test["metastasis_event"]
    ))

    # Deployment artifact is refit on every patient only after held-out performance is frozen.
    x_all, all_medians, all_means, all_stds = _fit_preprocessing(indexed[features])
    all_cox = x_all.copy()
    all_cox["time_to_event"] = indexed["time_to_event"].to_numpy()
    all_cox["metastasis_event"] = indexed["metastasis_event"].to_numpy()
    deployment_model = CoxPHFitter(penalizer=0.5, l1_ratio=0.1)
    deployment_model.fit(
        all_cox, duration_col="time_to_event", event_col="metastasis_event",
        show_progress=False,
    )
    deployment_model.brca_feature_list_ = features
    deployment_model.brca_medians_ = all_medians.to_dict()
    deployment_model.brca_means_ = all_means.to_dict()
    deployment_model.brca_stds_ = all_stds.to_dict()
    joblib.dump(deployment_model, models_dir / "cox_model.joblib")

    summary = deployment_model.summary.reset_index().rename(columns={"covariate": "feature"})
    summary.to_csv(tables / "cox_model_coefficients.csv", index=False)

    cnv_features = [feature for feature in selected if feature.startswith("cnv_")]
    if cnv_features:
        cnv = df[cnv_features].copy()
        cnv = cnv.fillna(cnv.median())
        df["cnv_burden"] = cnv.abs().mean(axis=1)
        df["cnv_burden_tertile"] = pd.qcut(
            df["cnv_burden"], 3, labels=["Low", "Middle", "High"], duplicates="drop"
        )
        _plot_km(
            df, "cnv_burden_tertile", "Disease-free survival by CNV-burden tertile",
            figures / "phase3_km_cnv_burden.png",
        )
    subtype_df = df[df["PAM50"].notna()].copy()
    keep_subtypes = subtype_df["PAM50"].value_counts()
    subtype_df = subtype_df[subtype_df["PAM50"].isin(keep_subtypes[keep_subtypes >= 20].index)]
    _plot_km(
        subtype_df, "PAM50", "Disease-free survival by PAM50 subtype",
        figures / "phase3_km_pam50.png",
    )

    metrics_path = models_dir / "metrics.json"
    metrics = read_json(metrics_path) if metrics_path.exists() else {}
    metrics["concordance_index"] = held_out_cindex
    metrics["survival"] = {
        "held_out_concordance_index": held_out_cindex,
        "n_cox_features": len(features),
        "penalizer": 0.5,
        "l1_ratio": 0.1,
        "evaluation": "fit on training partition, scored on untouched held-out partition",
        "deployment_artifact": "refit on all patients after evaluation",
    }
    write_json(metrics, metrics_path)
    print(f"[phase3 survival] held-out concordance index={held_out_cindex:.3f} "
          f"using {len(features)} penalized Cox features")
    print(f"[phase3 survival] model -> {models_dir / 'cox_model.joblib'}")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        announce_next(__file__, succeeded=False)
        raise
    else:
        announce_next(__file__)
