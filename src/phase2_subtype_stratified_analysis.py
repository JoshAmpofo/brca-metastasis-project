"""
Repeat the Phase 2 differential CNV analysis within each molecular subtype.

Inputs:
    - data/processed/brca_integrated_v1.parquet

Outputs:
    - data/results/tables/cnv_differential_by_subtype.parquet (adds a subtype column)

Must implement:
    - Stratify by ER+/ER-/HER2+/TNBC
    - Minimum subgroup-size guard — document and enforce the threshold used before testing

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
