"""
Validation checklist from BRCA_Pipeline_Build_Spec.md, Section 6.
Implement each as a real assertion once the corresponding pipeline artifact exists.
"""
import base64
import io
import json
import re
import sys
from pathlib import Path

import joblib
import pandas as pd
import pytest
import yaml


ROOT = Path(__file__).resolve().parents[1]


def _integrated_path() -> Path:
    return ROOT / "data" / "processed" / "brca_integrated_v1.parquet"

def test_integrated_table_schema():
    path = _integrated_path()
    assert path.exists(), "Run the Phase 1 pipeline before contract validation"
    df = pd.read_parquet(path)
    assert len(df) >= 500, (
        f"Integrated cohort has only {len(df)} patients; this looks like a smoke/capped "
        "acquisition rather than the full real-data Phase 1 artifact"
    )

    required = {
        "patient_id", "ER_status", "PR_status", "HER2_status", "PAM50",
        "TNBC_flag", "metastasis_event", "time_to_event", "age_at_diagnosis",
    }
    assert required <= set(df.columns)
    assert not df["patient_id"].isna().any()
    assert not df["patient_id"].duplicated().any()
    assert df["metastasis_event"].notna().all()
    assert set(df["metastasis_event"].unique()) == {0, 1}
    assert df["TNBC_flag"].notna().all()
    assert set(df["TNBC_flag"].unique()) <= {0, 1}
    assert df["time_to_event"].notna().all()
    assert (df["time_to_event"] >= 0).all()
    assert str(df["time_to_event"].dtype) == "float32"

    for prefix in ("cnv_", "expr_", "prot_"):
        columns = [c for c in df.columns if c.startswith(prefix)]
        assert columns, f"No {prefix} feature columns"
        assert all(str(df[c].dtype) == "float32" for c in columns)
        assert not (df[columns] == -999).any().any()

def test_feature_selection_cap():
    selected_path = ROOT / "data" / "processed" / "selected_features.json"
    if not selected_path.exists():
        pytest.skip("Phase 2 artifact not built yet")
    selected = json.loads(selected_path.read_text())
    cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())
    features = selected["features"]
    assert selected["n_features"] == len(features)
    assert selected["n_features"] <= selected["cap"]
    assert selected["cap"] == cfg["modeling"]["feature_cap"]
    columns = set(pd.read_parquet(_integrated_path()).columns)
    assert set(features) <= columns
    split = json.loads((ROOT / "data" / "processed" / "model_split.json").read_text())
    train_ids = set(split["train_patient_ids"])
    test_ids = set(split["test_patient_ids"])
    assert train_ids.isdisjoint(test_ids)
    assert train_ids | test_ids == set(pd.read_parquet(_integrated_path(), columns=["patient_id"])["patient_id"])

def test_model_metrics_present():
    metrics_path = ROOT / "models" / "metrics.json"
    if not metrics_path.exists():
        pytest.skip("Phase 3 artifacts not built yet")
    metrics = json.loads(metrics_path.read_text())
    features = json.loads((ROOT / "models" / "feature_list.json").read_text())
    model = joblib.load(ROOT / "models" / "best_classifier.joblib")
    assert "held_out_auc_roc" in metrics
    assert 0 <= metrics["held_out_auc_roc"] <= 1
    assert "concordance_index" in metrics
    assert 0 <= metrics["concordance_index"] <= 1
    if hasattr(model, "feature_names_in_"):
        assert list(model.feature_names_in_) == features

def test_app_imports_without_gpu_script():
    source = (ROOT / "app" / "app.py").read_text()
    assert "phase3_gpu_sensitivity" not in source


def test_app_serves_model_prediction():
    if not (ROOT / "models" / "best_classifier.joblib").exists():
        pytest.skip("Phase 3 artifacts not built yet")
    sys.path.insert(0, str(ROOT))
    from app.app import app

    features = json.loads((ROOT / "models" / "feature_list.json").read_text())
    row = pd.read_parquet(_integrated_path(), columns=features).head(1)
    upload = io.BytesIO(row.to_csv(index=False).encode())
    client = app.test_client()
    response = client.post(
        "/", data={"patient_csv": (upload, "patient.csv")},
        content_type="multipart/form-data",
    )
    assert response.status_code == 200
    assert b"Top local SHAP contributors" in response.data
    assert b"Not for clinical use" in response.data


def test_app_example_csv_and_manual_entry():
    if not (ROOT / "models" / "best_classifier.joblib").exists():
        pytest.skip("Phase 3 artifacts not built yet")
    sys.path.insert(0, str(ROOT))
    from app.app import app

    client = app.test_client()
    page = client.get("/")
    assert page.status_code == 200
    assert b"Enter values manually" in page.data
    assert b"expr_" in page.data

    example = client.get("/example-patient.csv")
    assert example.status_code == 200
    frame = pd.read_csv(io.BytesIO(example.data))
    assert len(frame) == 1
    assert 1 <= len(frame.columns) < 200
    assert all(column.encode() in page.data for column in frame.columns)

    response = client.post(
        "/",
        data={"input_mode": "manual", "manual_0": "4.25"},
    )
    assert response.status_code == 200
    assert b"manual entry" in response.data
    assert b"omitted features were median-imputed" in response.data

    batch = pd.concat([frame, frame], ignore_index=True)
    batch.insert(0, "patient_id", ["synthetic_1", "synthetic_2"])
    upload = io.BytesIO(batch.to_csv(index=False).encode())
    response = client.post(
        "/",
        data={"input_mode": "upload", "patient_csv": (upload, "batch.csv")},
        content_type="multipart/form-data",
    )
    assert response.status_code == 200
    assert b"Batch prediction summary" in response.data
    assert b"not reached" in response.data
    match = re.search(rb'data:text/csv;base64,([^\"]+)', response.data)
    assert match, "Batch response does not contain a downloadable CSV"
    results = pd.read_csv(io.BytesIO(base64.b64decode(match.group(1))))
    assert results["patient_id"].tolist() == ["synthetic_1", "synthetic_2"]
    assert {
        "classifier_score_percent",
        "cox_dfs_event_risk_1y_percent",
        "cox_dfs_event_risk_3y_percent",
        "cox_dfs_event_risk_5y_percent",
        "estimated_median_dfs_days",
    } <= set(results.columns)


def test_navigation_steps_point_to_real_files(capsys):
    import sys
    sys.path.insert(0, str(ROOT / "src" / "utils"))
    from pipeline_nav import PIPELINE_STEPS, announce_next

    for step in PIPELINE_STEPS:
        assert (ROOT / step["script"]).is_file(), step["script"]
        announce_next(step["script"])
        output = capsys.readouterr().out
        assert "DONE" in output
        assert "NEXT" in output or "Pipeline complete" in output

    first = PIPELINE_STEPS[0]
    announce_next(first["script"], succeeded=False)
    failure_output = capsys.readouterr().out
    assert "FAILED" in failure_output
    assert first["script"] in failure_output


def test_manuscript_bundle_contract():
    manifest_path = (
        ROOT / "data" / "results" / "figures" / "manuscript" / "figure_manifest.json"
    )
    if not manifest_path.exists():
        pytest.skip("Phase 5 artifact not built yet")
    manifest = json.loads(manifest_path.read_text())
    assert manifest["figure_count"] == 8
    assert manifest["generation_policy"] == "saved artifacts only; no fitting or retraining"
    assert "not distant metastasis" in manifest["outcome_definition"]
    for paths in manifest["figures"].values():
        assert {Path(path).suffix for path in paths} == {".png", ".pdf"}
        assert all((ROOT / path).is_file() for path in paths)
