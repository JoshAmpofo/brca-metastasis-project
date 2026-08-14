"""
Differential CNV analysis: metastasis-positive vs. -negative, across the full cohort.

Inputs:
    - data/processed/brca_integrated_v1.parquet

Outputs:
    - data/results/tables/cnv_differential_results.parquet (region, statistic, p-value, q-value)
    - frequency plots in data/results/figures/

Must implement:
    - Per-region differential test (e.g. Fisher's exact or Mann-Whitney)
    - Benjamini-Hochberg FDR correction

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
