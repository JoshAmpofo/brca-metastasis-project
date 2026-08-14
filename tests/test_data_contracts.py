"""
Validation checklist from BRCA_Pipeline_Build_Spec.md, Section 6.
Implement each as a real assertion once the corresponding pipeline artifact exists.
"""
import pytest

def test_integrated_table_schema():
    # TODO: assert all Section 3 columns present; patient_id has no duplicates;
    # metastasis_event is 0/1 only with no NaN.
    raise NotImplementedError

def test_feature_selection_cap():
    # TODO: assert selected_features.json's n_features <= config feature_cap,
    # and every listed feature exists as a column in the integrated table.
    raise NotImplementedError

def test_model_metrics_present():
    # TODO: assert models/metrics.json has held-out AUC-ROC and concordance index,
    # and models/feature_list.json order matches the trained classifier's expected input.
    raise NotImplementedError

def test_app_imports_without_gpu_script():
    # TODO: assert app/app.py does not import phase3_gpu_sensitivity.
    raise NotImplementedError
