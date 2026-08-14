"""
Command-line scorer: load the trained model and score a new patient feature CSV.

Inputs:
    - models/best_classifier.joblib
    - models/feature_list.json
    - a patient CSV path (argv)

Outputs:
    - stdout: risk score + top SHAP contributors

Must implement:
    - argparse CLI interface
    - Validate input CSV columns against feature_list.json order before predicting

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.
"""

def main():
    raise NotImplementedError


if __name__ == "__main__":
    main()
