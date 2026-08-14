"""
Generate SHAP explanations for the selected best classifier.

Inputs:
    - models/best_classifier.joblib

Outputs:
    - models/shap_explainer.joblib
    - SHAP summary + dependence plots

Must implement:
    - shap.TreeExplainer ONLY for tree models
    - If best model is the MLP: raise an explicit error, or fall back to shap.Explainer limited to the top ~50 features only — never KernelExplainer on the full feature set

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
