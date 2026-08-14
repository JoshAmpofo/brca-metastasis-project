"""
Normalize raw RNA-Seq counts into log2(CPM+1) expression features.

Inputs:
    - data/raw/rnaseq/ (STAR counts matrix)

Outputs:
    - data/processed/rnaseq_features.parquet  (patient_id + expr_* columns, float32)

Must implement:
    - CPM normalization
    - log2(x+1) transform
    - Low-count / near-zero-variance gene filtering before writing

Hardware constraint: load with dtype='float32' from the start, not float64-then-downcast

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
