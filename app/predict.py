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

SCORE_MEANING = (
    "The classifier percentage is an uncalibrated model score for the documented "
    "disease-free-survival recurrence/progression proxy. It is not the probability of "
    "'CNV metastasis' and is not a clinically validated absolute risk."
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

    def manual_feature_examples(self, limit: int = 10) -> list[dict]:
        """Return influential features and training medians for the teaching form."""
        model = self.classifier.named_steps.get("model")
        importance = getattr(model, "feature_importances_", None)
        if importance is not None and len(importance) == len(self.features):
            order = np.argsort(np.asarray(importance))[::-1]
            chosen = [self.features[index] for index in order[:limit]]
        else:
            chosen = self.features[:limit]

        imputer = self.classifier.named_steps.get("imputer")
        statistics = getattr(imputer, "statistics_", np.zeros(len(self.features)))
        medians = dict(zip(self.features, statistics))
        return [
            {
                "feature": feature,
                "example_value": f"{float(medians[feature]):.6g}",
                "family": feature.split("_", 1)[0],
            }
            for feature in chosen
        ]

    def _prepare(self, row: pd.DataFrame) -> tuple[pd.DataFrame, int]:
        if len(row) != 1:
            raise ValueError(f"Expected exactly one patient row, received {len(row)}")
        present = [feature for feature in self.features if feature in row.columns]
        if not present:
            raise ValueError(
                "Input contains none of the model's selected features. Download the feature "
                "template or provide columns named cnv_*, expr_*, and/or prot_* as selected."
            )
        prepared = row.reindex(columns=self.features).apply(
            pd.to_numeric, errors="coerce"
        ).astype("float32")
        prepared.index = [0]
        supplied_count = int(prepared.notna().sum(axis=1).iloc[0])
        if supplied_count == 0:
            raise ValueError("The patient row contains no numeric selected-feature values.")
        return prepared, supplied_count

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

    def _cox_input(self, prepared: pd.DataFrame) -> pd.DataFrame:
        features = list(self.cox_model.brca_feature_list_)
        medians = pd.Series(self.cox_model.brca_medians_).reindex(features)
        means = pd.Series(self.cox_model.brca_means_).reindex(features)
        stds = pd.Series(self.cox_model.brca_stds_).reindex(features).replace(0, 1)
        cox_row = prepared[features].astype("float64").fillna(medians)
        return (cox_row - means) / stds

    def _survival_trajectory(self, prepared: pd.DataFrame) -> list[dict]:
        cox_row = self._cox_input(prepared)
        maximum = float(self.cox_model.baseline_survival_.index.max())
        times = np.linspace(0, maximum, 25)
        survival = self.cox_model.predict_survival_function(cox_row, times=times).iloc[:, 0]
        return [
            {"days": round(float(day), 1), "estimated_event_risk": round(1 - float(value), 6)}
            for day, value in survival.items()
        ]

    def _survival_summary(self, prepared: pd.DataFrame) -> dict:
        cox_row = self._cox_input(prepared)
        horizons = np.asarray([365.25, 3 * 365.25, 5 * 365.25])
        horizon_survival = self.cox_model.predict_survival_function(
            cox_row, times=horizons
        ).iloc[:, 0]
        full_survival = self.cox_model.predict_survival_function(cox_row).iloc[:, 0]
        below_half = full_survival[full_survival <= 0.5]
        median_days = None if below_half.empty else round(float(below_half.index[0]), 1)
        return {
            "cox_event_risk_1y": round(1 - float(horizon_survival.iloc[0]), 6),
            "cox_event_risk_3y": round(1 - float(horizon_survival.iloc[1]), 6),
            "cox_event_risk_5y": round(1 - float(horizon_survival.iloc[2]), 6),
            "estimated_median_dfs_days": median_days,
        }

    def _classification_summary(self, prepared: pd.DataFrame) -> dict:
        probability = float(self.classifier.predict_proba(prepared)[0, 1])
        threshold = float(self.metrics["decision_threshold_from_training_oof_youden"])
        return {
            "risk_score": probability,
            "risk_percent": round(probability * 100, 1),
            "decision_threshold": threshold,
            "risk_class": "higher" if probability >= threshold else "lower",
        }

    def predict(self, row: pd.DataFrame) -> dict:
        prepared, supplied = self._prepare(row)
        return {
            **self._classification_summary(prepared),
            "features_supplied": supplied,
            "features_expected": len(self.features),
            "top_contributors": self._local_shap(prepared),
            "risk_trajectory": self._survival_trajectory(prepared),
            "model": self.metrics["best_model"],
            "held_out_auc_roc": self.metrics["held_out_auc_roc"],
            "limitation": LIMITATION,
        }

    def predict_batch(self, frame: pd.DataFrame, max_rows: int = 100) -> pd.DataFrame:
        """Score multiple patients without expensive per-row SHAP explanations."""
        if frame.empty:
            raise ValueError("The uploaded CSV has no patient rows.")
        if len(frame) > max_rows:
            raise ValueError(f"Batch uploads are limited to {max_rows} patient rows.")

        rows = []
        for position in range(len(frame)):
            try:
                prepared, supplied = self._prepare(frame.iloc[[position]])
            except ValueError as exc:
                raise ValueError(f"Row {position + 1}: {exc}") from exc
            classification = self._classification_summary(prepared)
            survival = self._survival_summary(prepared)
            patient_id = (
                str(frame.iloc[position]["patient_id"])
                if "patient_id" in frame.columns and pd.notna(frame.iloc[position]["patient_id"])
                else f"row_{position + 1}"
            )
            rows.append({
                "row": position + 1,
                "patient_id": patient_id,
                "classifier_score_percent": classification["risk_percent"],
                "classifier_score": round(classification["risk_score"], 8),
                "score_class": classification["risk_class"],
                "features_supplied": supplied,
                "features_expected": len(self.features),
                "cox_dfs_event_risk_1y_percent": round(survival["cox_event_risk_1y"] * 100, 2),
                "cox_dfs_event_risk_3y_percent": round(survival["cox_event_risk_3y"] * 100, 2),
                "cox_dfs_event_risk_5y_percent": round(survival["cox_event_risk_5y"] * 100, 2),
                "estimated_median_dfs_days": survival["estimated_median_dfs_days"],
            })
        return pd.DataFrame(rows)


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
