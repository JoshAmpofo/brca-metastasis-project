"""
Prediction logic shared by the Flask app and predict_cli.py.

Inputs:
    - a patient feature row/DataFrame

Outputs:
    - risk score, SHAP explanation, survival curve estimate

Must implement:
    - Single function used by both app.py and cli/predict_cli.py to avoid logic drift

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src" / "utils"))


LIMITATION = (
    "Research demonstration only. The outcome is a disease-free-survival proxy "
    "(recurrence/progression, including local recurrence), not strict distant metastasis. "
    "Held-out model performance did not support clinical use."
)


def _class_one_values(values):
    if isinstance(values, list):
        return np.asarray(values[-1])
    values = np.asarray(values)
    if values.ndim == 3 and values.shape[-1] == 2:
        return values[:, :, 1]
    return values


class Predictor:
    def __init__(self, models_dir: Path | None = None):
        self.models_dir = models_dir or ROOT / "models"
        self.classifier = joblib.load(self.models_dir / "best_classifier.joblib")
        self.cox_model = joblib.load(self.models_dir / "cox_model.joblib")
        self.shap_explainer = joblib.load(self.models_dir / "shap_explainer.joblib")
        self.features = json.loads((self.models_dir / "feature_list.json").read_text())
        self.metrics = json.loads((self.models_dir / "metrics.json").read_text())

    def _prepare(self, row: pd.DataFrame) -> tuple[pd.DataFrame, int]:
        if len(row) != 1:
            raise ValueError(f"Expected exactly one patient row, received {len(row)}")
        supplied = [feature for feature in self.features if feature in row.columns]
        if not supplied:
            raise ValueError(
                "Input contains none of the model's selected features. Download the feature "
                "template or provide columns named cnv_*, expr_*, and/or prot_* as selected."
            )
        prepared = row.reindex(columns=self.features).apply(
            pd.to_numeric, errors="coerce"
        ).astype("float32")
        prepared.index = [0]
        return prepared, len(supplied)

    def _local_shap(self, prepared: pd.DataFrame) -> list[dict]:
        if self.metrics["best_model"] == "mlp":
            top_features = self.features[:50]
            explanation = self.shap_explainer(prepared[top_features])
            values = np.asarray(explanation.values)[0]
            feature_names = top_features
        else:
            transformed = self.classifier[:-1].transform(prepared)
            values = _class_one_values(self.shap_explainer.shap_values(transformed))[0]
            feature_names = self.features
        order = np.argsort(np.abs(values))[::-1][:10]
        return [
            {
                "feature": feature_names[index],
                "shap_value": float(values[index]),
                "direction": "increases risk" if values[index] >= 0 else "decreases risk",
            }
            for index in order
        ]

    def _survival_trajectory(self, prepared: pd.DataFrame) -> list[dict]:
        features = list(self.cox_model.brca_feature_list_)
        medians = pd.Series(self.cox_model.brca_medians_).reindex(features)
        means = pd.Series(self.cox_model.brca_means_).reindex(features)
        stds = pd.Series(self.cox_model.brca_stds_).reindex(features).replace(0, 1)
        cox_row = prepared[features].astype("float64").fillna(medians)
        cox_row = (cox_row - means) / stds
        maximum = float(self.cox_model.baseline_survival_.index.max())
        times = np.linspace(0, maximum, 25)
        survival = self.cox_model.predict_survival_function(cox_row, times=times).iloc[:, 0]
        return [
            {"days": round(float(day), 1), "estimated_event_risk": round(1 - float(value), 6)}
            for day, value in survival.items()
        ]

    def predict(self, row: pd.DataFrame) -> dict:
        prepared, supplied = self._prepare(row)
        probability = float(self.classifier.predict_proba(prepared)[0, 1])
        threshold = float(self.metrics["decision_threshold_from_training_oof_youden"])
        return {
            "risk_score": probability,
            "risk_percent": round(probability * 100, 1),
            "decision_threshold": threshold,
            "risk_class": "higher" if probability >= threshold else "lower",
            "features_supplied": supplied,
            "features_expected": len(self.features),
            "top_contributors": self._local_shap(prepared),
            "risk_trajectory": self._survival_trajectory(prepared),
            "model": self.metrics["best_model"],
            "held_out_auc_roc": self.metrics["held_out_auc_roc"],
            "limitation": LIMITATION,
        }


_PREDICTOR = None


def get_predictor() -> Predictor:
    global _PREDICTOR
    if _PREDICTOR is None:
        _PREDICTOR = Predictor()
    return _PREDICTOR


def predict_patient(row: pd.DataFrame) -> dict:
    """Shared single-patient API used by Flask and the CLI."""
    return get_predictor().predict(row)

def main():
    template = pd.DataFrame(columns=get_predictor().features)
    print(f"Predictor ready: {len(template.columns)} expected features")


if __name__ == "__main__":
    main()
