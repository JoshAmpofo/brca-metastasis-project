"""
Normalize the converted RPPA matrix into final proteomics features.

Inputs:
    - data/processed/proteomics_raw_matrix.parquet

Outputs:
    - data/processed/proteomics_features.parquet  (patient_id + prot_* columns, float32)

Must implement:
    - Normalization method documented in docstring (e.g. median-centering per antibody)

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
