"""
Orchestrate Phase 3: classifiers -> survival -> SHAP. Skips the GPU script unless --gpu-sensitivity is passed.

Inputs:
    - n/a (calls other Phase 3 scripts)

Outputs:
    - n/a (delegates to called scripts' outputs)

Must implement:
    - Call hardware_guard.report() before starting
    - Accept --gpu-sensitivity flag to optionally also run phase3_gpu_sensitivity.py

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
