"""
Flask app entrypoint. Must run via `flask run` with no external services required.

Inputs:
    - models/best_classifier.joblib, cox_model.joblib, shap_explainer.joblib

Outputs:
    - Web UI at / for uploading a patient CSV and viewing risk score, SHAP plot, risk trajectory

Must implement:
    - No Redis/Postgres/background workers — must be servable standalone

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.
"""
from __future__ import annotations

import base64
import io
from pathlib import Path

import pandas as pd
from flask import Flask, Response, render_template, request, send_file

try:
    from .predict import LIMITATION, SCORE_MEANING, get_predictor, predict_patient
except ImportError:  # `python app/app.py` / `cd app && flask run`
    from predict import LIMITATION, SCORE_MEANING, get_predictor, predict_patient


app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = 2 * 1024 * 1024
ROOT = Path(__file__).resolve().parents[1]
EXAMPLE_CSV = ROOT / "examples" / "example_patient.csv"


def _decorate_result(result: dict, input_method: str) -> dict:
    values = [item["shap_value"] for item in result["top_contributors"]]
    scale = max(max(abs(value) for value in values), 1e-9)
    for item in result["top_contributors"]:
        item["bar_width"] = round(abs(item["shap_value"]) / scale * 100, 1)
    trajectory = result["risk_trajectory"]
    result["trajectory_points"] = " ".join(
        f"{30 + i / max(len(trajectory) - 1, 1) * 560:.1f},"
        f"{210 - point['estimated_event_risk'] * 180:.1f}"
        for i, point in enumerate(trajectory)
    )
    result["trajectory_last"] = trajectory[-1]
    result["input_method"] = input_method
    return result


@app.route("/", methods=["GET", "POST"])
def index():
    predictor = get_predictor()
    manual_features = predictor.manual_feature_examples()
    result = None
    batch_results = None
    batch_download = None
    error = None
    if request.method == "POST":
        input_mode = request.form.get("input_mode", "upload")
        try:
            if input_mode == "manual":
                supplied = {}
                for index, item in enumerate(manual_features):
                    value = request.form.get(f"manual_{index}", "").strip()
                    if value:
                        supplied[item["feature"]] = value
                if not supplied:
                    raise ValueError("Enter at least one numeric feature value.")
                frame = pd.DataFrame([supplied])
                result = _decorate_result(predict_patient(frame), "manual entry")
            elif input_mode == "upload":
                upload = request.files.get("patient_csv")
                if upload is None or not upload.filename:
                    raise ValueError("Choose a patient CSV file.")
                if not upload.filename.lower().endswith(".csv"):
                    raise ValueError("Only .csv uploads are accepted.")
                frame = pd.read_csv(upload.stream, nrows=102)
                if frame.empty:
                    raise ValueError("The uploaded CSV has no patient rows.")
                if len(frame) == 1:
                    result = _decorate_result(predict_patient(frame), "CSV upload")
                else:
                    batch = predictor.predict_batch(frame)
                    display_batch = batch.astype(object).where(batch.notna(), None)
                    batch_results = display_batch.to_dict(orient="records")
                    csv_bytes = batch.to_csv(index=False, na_rep="not_reached").encode()
                    batch_download = base64.b64encode(csv_bytes).decode("ascii")
            else:
                raise ValueError("Unknown input mode.")
        except Exception as exc:
            error = str(exc)
    return render_template(
        "index.html",
        result=result,
        error=error,
        limitation=LIMITATION,
        score_meaning=SCORE_MEANING,
        manual_features=manual_features,
        header_example=", ".join(item["feature"] for item in manual_features[:5]),
        batch_results=batch_results,
        batch_download=batch_download,
    )


@app.get("/feature-template.csv")
def feature_template():
    output = io.StringIO()
    pd.DataFrame(columns=get_predictor().features).to_csv(output, index=False)
    return Response(
        output.getvalue(), mimetype="text/csv",
        headers={"Content-Disposition": "attachment; filename=brca_patient_feature_template.csv"},
    )


@app.get("/example-patient.csv")
def example_patient():
    if not EXAMPLE_CSV.exists():
        return {"error": "example CSV is missing from this installation"}, 404
    return send_file(
        EXAMPLE_CSV,
        mimetype="text/csv",
        as_attachment=True,
        download_name="brca_synthetic_example_patient.csv",
    )


@app.get("/health")
def health():
    return {"status": "ok", "model": get_predictor().metrics["best_model"]}

def main():
    app.run(host="127.0.0.1", port=5000, debug=False)


if __name__ == "__main__":
    main()
