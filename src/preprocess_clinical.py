"""
Extract clinical, subtype, and outcome features, deriving the modeling labels.

Inputs:
    - data/raw/clinical/ (clinical CSV + subtype CSV)

Outputs:
    - data/processed/clinical_features.parquet

Must implement:
    - Derive metastasis_event (0/1) and time_to_event (days) from raw follow-up fields — verify exact source column names against the real export, do not assume
    - Derive TNBC_flag = (ER_status=='Negative' & PR_status=='Negative' & HER2_status=='Negative')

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
