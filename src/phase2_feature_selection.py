"""
Select the final modeling feature set from all Phase 2 analyses.

Inputs:
    - Phase 2 analysis outputs
    - data/processed/brca_integrated_v1.parquet
    - config/config.yaml (modeling.feature_cap)

Outputs:
    - data/processed/selected_features.json

Must implement:
    - mRMR ranking
    - LASSO with CV-selected alpha
    - Random Forest importance
    - Rank-average the three methods
    - HARD-ENFORCE feature_cap from config.yaml — must raise, not warn, if exceeded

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
