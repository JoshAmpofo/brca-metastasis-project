"""
Model time-to-metastasis using Kaplan-Meier and Cox Proportional Hazards.

Inputs:
    - data/processed/brca_integrated_v1.parquet filtered to data/processed/selected_features.json
    - time_to_event / metastasis_event columns

Outputs:
    - models/cox_model.joblib
    - KM figures stratified by CNV-burden tertile and subtype
    - concordance index appended to models/metrics.json

Must implement:
    - lifelines.KaplanMeierFitter
    - lifelines.CoxPHFitter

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
