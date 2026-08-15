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
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "app"))
from predict import get_predictor  # noqa: E402

def main():
    parser = argparse.ArgumentParser(description="Score BRCA patient feature rows")
    parser.add_argument("input_csv", type=Path, help="CSV with one or more patient rows")
    parser.add_argument("--output", type=Path, help="optional JSON output path")
    parser.add_argument(
        "--strict", action="store_true",
        help="require every selected feature in exact training order (default allows imputation)",
    )
    args = parser.parse_args()

    if not args.input_csv.exists():
        parser.error(f"input file does not exist: {args.input_csv}")
    frame = pd.read_csv(args.input_csv)
    if frame.empty:
        parser.error("input CSV has no patient rows")

    predictor = get_predictor()
    feature_columns = [column for column in frame.columns if column in predictor.features]
    if args.strict and feature_columns != predictor.features:
        missing = [feature for feature in predictor.features if feature not in feature_columns]
        parser.error(
            f"strict validation failed: feature order/content does not match training; "
            f"{len(missing)} missing"
        )
    if not feature_columns:
        parser.error("input CSV contains none of the selected model features")

    results = []
    for position in range(len(frame)):
        result = predictor.predict(frame.iloc[[position]])
        result["row"] = position
        if "patient_id" in frame.columns:
            result["patient_id"] = str(frame.iloc[position]["patient_id"])
        results.append(result)

    payload = {"predictions": results}
    rendered = json.dumps(payload, indent=2)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered + "\n")
        print(f"Wrote {len(results)} prediction(s) -> {args.output}")
    else:
        print(rendered)


if __name__ == "__main__":
    main()
