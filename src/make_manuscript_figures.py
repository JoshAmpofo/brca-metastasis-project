"""
Regenerate headline manuscript figures from saved results/model artifacts only (no retraining).

Inputs:
    - data/results/*
    - models/*

Outputs:
    - Publication-resolution figures: CNV frequency, subtype comparison, ROC curves, SHAP summary, KM curves

Must implement:
    - Read-only against existing artifacts — must not trigger any retraining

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
