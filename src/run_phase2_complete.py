"""
Orchestrate all Phase 2 scripts in dependency order.

Inputs:
    - n/a (calls other Phase 2 scripts)

Outputs:
    - n/a (delegates to called scripts' outputs)

Must implement:
    - Call hardware_guard.report() before starting
    - Run cnv_analysis -> subtype_stratified_analysis -> cnv_gene_correlation -> feature_selection in order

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
