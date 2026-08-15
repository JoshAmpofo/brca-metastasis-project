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
import argparse  # noqa: E402
import subprocess  # noqa: E402
import time  # noqa: E402

import hardware_guard  # noqa: E402
from io_utils import load_config  # noqa: E402

def main():
    parser = argparse.ArgumentParser(description="Run BRCA Phase 3 end-to-end")
    parser.add_argument("--gpu-sensitivity", action="store_true", help="advanced-compute optional run")
    args = parser.parse_args()

    cfg = load_config()
    hardware_guard.report(
        "Phase 3 complete: classifiers, survival, SHAP",
        est_ram_gb={"tier1_4gb": 3, "tier2_16gb": 6},
        est_minutes={"tier1_4gb": 20, "tier2_16gb": 10},
        cfg=cfg,
    )
    steps = [
        ("Classifier training and held-out evaluation", "src/phase3_train_classifiers.py", []),
        ("Survival modeling", "src/phase3_survival_analysis.py", []),
        ("SHAP interpretability", "src/phase3_shap_interpretability.py", []),
    ]
    if args.gpu_sensitivity:
        steps.append(("Optional GPU sensitivity", "src/phase3_gpu_sensitivity.py", []))

    started = time.time()
    for label, script, extra in steps:
        step_started = time.time()
        print("\n" + "=" * 60)
        print(f"  {label}")
        print("=" * 60)
        subprocess.run([sys.executable, script, *extra], check=True)
        print(f"[timing] {label}: {time.time() - step_started:.1f}s")

    print("\n" + "=" * 60)
    print(f"DONE  Phase 3 complete in {time.time() - started:.1f}s")
    print("NEXT  cd app && flask run  -- Launch the prediction application")
    print("NEXT  python src/make_manuscript_figures.py  -- Build publication figures")
    print("=" * 60)


if __name__ == "__main__":
    main()
