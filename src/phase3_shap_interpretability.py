"""
Generate SHAP explanations for the selected best classifier.

Inputs:
    - models/best_classifier.joblib

Outputs:
    - models/shap_explainer.joblib
    - SHAP summary + dependence plots

Must implement:
    - shap.TreeExplainer ONLY for tree models
    - If best model is the MLP: raise an explicit error, or fall back to shap.Explainer limited to the top ~50 features only — never KernelExplainer on the full feature set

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
import shap  # noqa: E402

from io_utils import load_config, read_json, read_parquet, resolve_path  # noqa: E402
from shap_utils import TopFeaturePredictor  # noqa: E402


def _class_one_values(values):
    if isinstance(values, list):
        return np.asarray(values[-1])
    values = np.asarray(values)
    if values.ndim == 3 and values.shape[-1] == 2:
        return values[:, :, 1]
    return values


def main():
    cfg = load_config()
    processed = resolve_path(cfg["paths"]["processed_dir"])
    results_dir = resolve_path(cfg["paths"]["results_dir"])
    models_dir = resolve_path(cfg["paths"]["models_dir"])
    figures = results_dir / "figures"
    tables = results_dir / "tables"
    figures.mkdir(parents=True, exist_ok=True)
    tables.mkdir(parents=True, exist_ok=True)

    model = joblib.load(models_dir / "best_classifier.joblib")
    metrics = read_json(models_dir / "metrics.json")
    features = read_json(models_dir / "feature_list.json")
    split = read_json(processed / "model_split.json")
    df = read_parquet(processed / "brca_integrated_v1.parquet").set_index("patient_id")
    maximum = int(cfg.get("phase3", {}).get("shap_max_samples", 200))
    sample = df.loc[split["test_patient_ids"], features].head(maximum)
    best_name = metrics["best_model"]

    if best_name == "mlp":
        # Explicit safe fallback: only 50 variables vary; all omitted inputs stay at a
        # training-derived median. This avoids KernelExplainer over the full 200 features.
        top_features = features[:50]
        train = df.loc[split["train_patient_ids"], features]
        baseline = train.median().fillna(0.0)
        predictor = TopFeaturePredictor(model, features, top_features, baseline)
        background = train[top_features].fillna(baseline[top_features]).head(30)
        explained = sample[top_features].fillna(baseline[top_features]).head(50)
        explainer = shap.Explainer(predictor, background, algorithm="permutation")
        explanation = explainer(explained, max_evals=2 * len(top_features) + 1)
        shap_values = np.asarray(explanation.values)
        plot_values = explained.to_numpy()
        plot_features = top_features
        method = "permutation Explainer limited to top 50 features (MLP fallback)"
    else:
        final_estimator = model.named_steps["model"]
        transformed = model[:-1].transform(sample)
        explainer = shap.TreeExplainer(final_estimator)
        shap_values = _class_one_values(explainer.shap_values(transformed))
        plot_values = np.asarray(transformed)
        plot_features = features
        method = f"TreeExplainer ({best_name})"

    if shap_values.ndim != 2:
        raise ValueError(f"Unexpected SHAP value shape: {shap_values.shape}")
    joblib.dump(explainer, models_dir / "shap_explainer.joblib")

    importance = pd.DataFrame({
        "feature": plot_features,
        "mean_abs_shap": np.abs(shap_values).mean(axis=0),
        "explainer_method": method,
    }).sort_values("mean_abs_shap", ascending=False)
    importance.to_parquet(tables / "shap_feature_importance.parquet", index=False)

    plt.figure(figsize=(9, 8))
    shap.summary_plot(
        shap_values, plot_values, feature_names=plot_features,
        max_display=20, show=False,
    )
    plt.tight_layout()
    plt.savefig(figures / "phase3_shap_summary.png", dpi=200, bbox_inches="tight")
    plt.close()

    top_feature = importance.iloc[0]["feature"]
    top_index = plot_features.index(top_feature)
    plt.figure(figsize=(7, 5))
    shap.dependence_plot(
        top_index, shap_values, plot_values, feature_names=plot_features,
        interaction_index=None, show=False,
    )
    plt.tight_layout()
    plt.savefig(figures / "phase3_shap_dependence_top_feature.png", dpi=200, bbox_inches="tight")
    plt.close()

    print(f"[phase3 SHAP] {method}; explained {shap_values.shape[0]} patients x "
          f"{shap_values.shape[1]} features")
    print(f"[phase3 SHAP] top feature: {top_feature}; explainer -> "
          f"{models_dir / 'shap_explainer.joblib'}")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        announce_next(__file__, succeeded=False)
        raise
    else:
        announce_next(__file__)
