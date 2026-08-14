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

def main():
    raise NotImplementedError


if __name__ == "__main__":
    main()
