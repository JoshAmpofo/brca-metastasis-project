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

import io

import pandas as pd
from flask import Flask, Response, render_template, request

try:
    from .predict import LIMITATION, get_predictor, predict_patient
except ImportError:  # `python app/app.py` / `cd app && flask run`
    from predict import LIMITATION, get_predictor, predict_patient


app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = 2 * 1024 * 1024


@app.route("/", methods=["GET", "POST"])
def index():
    result = None
    error = None
    if request.method == "POST":
        upload = request.files.get("patient_csv")
        if upload is None or not upload.filename:
            error = "Choose a patient CSV file."
        elif not upload.filename.lower().endswith(".csv"):
            error = "Only .csv uploads are accepted."
        else:
            try:
                frame = pd.read_csv(upload.stream, nrows=2)
                if len(frame) != 1:
                    raise ValueError("The web app accepts exactly one patient row per upload.")
                result = predict_patient(frame)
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
            except Exception as exc:
                error = str(exc)
    return render_template("index.html", result=result, error=error, limitation=LIMITATION)


@app.get("/feature-template.csv")
def feature_template():
    output = io.StringIO()
    pd.DataFrame(columns=get_predictor().features).to_csv(output, index=False)
    return Response(
        output.getvalue(), mimetype="text/csv",
        headers={"Content-Disposition": "attachment; filename=brca_patient_feature_template.csv"},
    )


@app.get("/health")
def health():
    return {"status": "ok", "model": get_predictor().metrics["best_model"]}

def main():
    app.run(host="127.0.0.1", port=5000, debug=False)


if __name__ == "__main__":
    main()
