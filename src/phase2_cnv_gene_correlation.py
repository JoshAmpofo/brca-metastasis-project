"""
Correlate flagged CNV regions against expression of genes in the same genomic region.

Inputs:
    - data/results/tables/cnv_differential_results.parquet
    - data/processed/brca_integrated_v1.parquet

Outputs:
    - data/results/tables/cnv_expression_correlation.parquet

Must implement:
    - Correlation test per flagged region-gene pair
    - Multiple-testing correction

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
