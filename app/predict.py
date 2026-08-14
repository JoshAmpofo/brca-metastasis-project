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

def main():
    raise NotImplementedError


if __name__ == "__main__":
    main()
