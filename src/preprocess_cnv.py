"""
Process raw CNV segment data into per-patient region/gene-level features.

Inputs:
    - data/raw/cnv/ (raw segment file from download_tcga_data.R or GDC manifest)

Outputs:
    - data/processed/cnv_features.parquet  (patient_id + cnv_* columns, float32)

Must implement:
    - Segment-to-gene/region mapping (bedtools intersect or coordinate lookup)
    - Aggregation of overlapping segments per patient
    - Document discretization thresholds used, if any

Hardware constraint: chunk the segment file if >200MB; del + gc.collect() between raw and aggregated stages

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
