"""
Merge all processed data types into the single canonical integrated table.

Inputs:
    - data/processed/cnv_features.parquet
    - data/processed/rnaseq_features.parquet
    - data/processed/clinical_features.parquet
    - data/processed/proteomics_features.parquet

Outputs:
    - data/processed/brca_integrated_v1.parquet  (full schema per Build Spec Section 3)

Must implement:
    - Inner-join on patient_id by default
    - Log a report of which patients were dropped and from which data type — needed for the manuscript's cohort-selection paragraph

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
