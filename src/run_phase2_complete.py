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
import subprocess  # noqa: E402
import time  # noqa: E402

import hardware_guard  # noqa: E402
from io_utils import load_config  # noqa: E402


STEPS = [
    ("Overall differential CNV analysis", "src/phase2_cnv_analysis.py"),
    ("Subtype-stratified CNV analysis", "src/phase2_subtype_stratified_analysis.py"),
    ("CNV-expression correlation", "src/phase2_cnv_gene_correlation.py"),
    ("Combined feature selection", "src/phase2_feature_selection.py"),
]

def main():
    cfg = load_config()
    hardware_guard.report(
        "Phase 2 complete: CNV discovery, subtype tests, correlation, feature selection",
        est_ram_gb={"tier1_4gb": 3, "tier2_16gb": 5},
        est_minutes={"tier1_4gb": 15, "tier2_16gb": 6},
        cfg=cfg,
    )
    started = time.time()
    for label, script in STEPS:
        step_started = time.time()
        print("\n" + "=" * 60)
        print(f"  {label}")
        print("=" * 60)
        subprocess.run([sys.executable, script], check=True)
        print(f"[timing] {label}: {time.time() - step_started:.1f}s")

    print("\n" + "=" * 60)
    print(f"DONE  Phase 2 complete in {time.time() - started:.1f}s")
    print("NEXT  python src/run_phase3_complete.py  -- Train and interpret models")
    print("=" * 60)


if __name__ == "__main__":
    main()
