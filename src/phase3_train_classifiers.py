"""
Train and compare Random Forest, XGBoost, LightGBM, and a small MLP classifier.

Inputs:
    - data/processed/brca_integrated_v1.parquet filtered to data/processed/selected_features.json
    - config/config.yaml (hardware.tier)

Outputs:
    - models/best_classifier.joblib
    - models/metrics.json

Must implement:
    - 5-fold stratified CV for every model
    - Hyperparameter grid selected by HARDWARE_TIER (see Build Spec Section 7 tiered table)
    - tree_method='hist' for XGBoost
    - n_jobs read from config, never hardcoded to -1
    - Select best model by held-out AUC-ROC

See BRCA_Pipeline_Build_Spec.md, Section 4, for the full spec.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "utils"))
from pipeline_nav import announce_next  # noqa: E402

def main():
    raise NotImplementedError
    # TODO: once the body above is implemented, announce_next(__file__) must be the
    # last line that runs -- success or failure -- per the Navigation Logging Convention
    # in BRCA_Pipeline_Build_Spec.md Section 8.
    announce_next(__file__)


if __name__ == "__main__":
    main()
