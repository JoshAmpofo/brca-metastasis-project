"""
Central navigation map for the BRCA pipeline.

Every phase script calls announce_next(__file__) as its final action -- success or
failure -- so a student always sees what to run next without going back to the guide.

PIPELINE_STEPS mirrors Section 5 (Execution Order / Dependency Graph) of
BRCA_Pipeline_Build_Spec.md exactly. If the execution order ever changes, update it
here AND in Section 5 -- this list and that diagram must never drift apart.

path: "A" (staged data, default), "B" (full self-download, optional), or "both"
"""

import os

PIPELINE_STEPS = [
    {"n": 1,  "script": "scripts/fetch_staged_package.sh",         "path": "A",    "phase": 1, "label": "Fetch the pre-integrated dataset"},
    {"n": 1,  "script": "src/utils/gdc_client.py",                 "path": "B",    "phase": 1, "label": "[Path B] Download raw Primary Tumor data", "command": "python src/utils/gdc_client.py --fetch"},
    {"n": 2,  "script": "src/preprocess_cnv.py",                   "path": "B",    "phase": 1, "label": "[Path B] Process CNV segments"},
    {"n": 3,  "script": "src/preprocess_rnaseq.py",                "path": "B",    "phase": 1, "label": "[Path B] Normalize RNA-Seq counts"},
    {"n": 4,  "script": "src/preprocess_clinical.py",              "path": "B",    "phase": 1, "label": "[Path B] Extract clinical/subtype features"},
    {"n": 5,  "script": "src/convert_proteomics.py",               "path": "B",    "phase": 1, "label": "[Path B] Convert RPPA proteomics"},
    {"n": 6,  "script": "src/preprocess_proteomics.py",            "path": "B",    "phase": 1, "label": "[Path B] Normalize proteomics features"},
    {"n": 7,  "script": "src/integrate_data.py",                   "path": "B",    "phase": 1, "label": "[Path B] Integrate all data types"},
    {"n": 8,  "script": "src/build_qc_report.py",                  "path": "both", "phase": 1, "label": "Run QC on the integrated dataset"},
    {"n": 9,  "script": "src/phase2_cnv_analysis.py",              "path": "both", "phase": 2, "label": "Differential CNV analysis"},
    {"n": 10, "script": "src/phase2_subtype_stratified_analysis.py","path": "both", "phase": 2, "label": "Subtype-stratified CNV analysis"},
    {"n": 11, "script": "src/phase2_cnv_gene_correlation.py",      "path": "both", "phase": 2, "label": "CNV-expression correlation"},
    {"n": 12, "script": "src/phase2_feature_selection.py",         "path": "both", "phase": 2, "label": "Select final modeling features"},
    {"n": 13, "script": "src/phase3_train_classifiers.py",         "path": "both", "phase": 3, "label": "Train classifiers (RF/XGBoost/LightGBM/MLP)"},
    {"n": 14, "script": "src/phase3_survival_analysis.py",         "path": "both", "phase": 3, "label": "Survival / time-to-metastasis modeling"},
    {"n": 15, "script": "src/phase3_shap_interpretability.py",     "path": "both", "phase": 3, "label": "SHAP interpretability"},
    {"n": 16, "script": "app/app.py",                              "path": "both", "phase": 4, "label": "Launch the Flask app (flask run)"},
    {"n": 17, "script": "src/make_manuscript_figures.py",          "path": "both", "phase": 5, "label": "Regenerate manuscript figures"},
]


def _find(current: str):
    current = current.replace(os.sep, "/")
    for s in PIPELINE_STEPS:
        if current == s["script"] or current.endswith("/" + s["script"]):
            return s
    return None


def announce_next(current_file: str, succeeded: bool = True) -> None:
    """Call as the final action of any phase script, passing __file__ (or a path string
    for non-Python callers via _pipeline_nav.sh)."""
    current = os.path.relpath(current_file).replace(os.sep, "/")
    step = _find(current)
    print("\n" + "=" * 60)
    if step is None:
        print(f"[pipeline_nav] '{current}' is not in PIPELINE_STEPS -- nothing to announce.")
        print("=" * 60 + "\n")
        return

    if not succeeded:
        runner = "python" if step["script"].endswith(".py") else (
            "bash" if step["script"].endswith(".sh") else "Rscript"
        )
        retry_command = step.get("command", f"{runner} {step['script']}")
        print(f"FAILED  Step {step['n']}: {step['label']}  (Phase {step['phase']})")
        print(f"NEXT    Fix the error above, then retry: {retry_command}")
        print("=" * 60 + "\n")
        return

    print(f"DONE  Step {step['n']}: {step['label']}  (Phase {step['phase']})")
    remaining = sorted(
        (s for s in PIPELINE_STEPS if s["n"] > step["n"]), key=lambda s: s["n"]
    )
    if not remaining:
        print("This was the final step. Pipeline complete.")
        print("=" * 60 + "\n")
        return

    # Only offer steps reachable from the path the student is actually on. Without this
    # filter, finishing a Path-A step would incorrectly recommend a Path-B-only script
    # just because it happens to have the next sequential step number.
    if step["path"] in ("A", "B"):
        reachable = [s for s in remaining if s["path"] in (step["path"], "both")]
    else:
        reachable = remaining

    next_n = reachable[0]["n"]
    next_candidates = [s for s in reachable if s["n"] == next_n]

    if len(next_candidates) > 1:
        # Fork point (e.g. right after data acquisition, Path A and Path B diverge)
        for cand in next_candidates:
            tag = "Path A (default)" if cand["path"] == "A" else "Path B (optional)"
            print(f"NEXT  If you're on {tag}: python {cand['script']}  -- {cand['label']}")
    else:
        nxt = next_candidates[0]
        runner = "python" if nxt["script"].endswith(".py") else (
            "bash" if nxt["script"].endswith(".sh") else "Rscript"
        )
        launch_note = " (then: flask run)" if nxt["script"] == "app/app.py" else ""
        command = nxt.get("command", f"{runner} {nxt['script']}")
        print(f"NEXT  {command}{launch_note}  -- {nxt['label']}")
    print("=" * 60 + "\n")


if __name__ == "__main__":
    import sys
    if len(sys.argv) != 2:
        print("Usage: python pipeline_nav.py <path/to/script/that/just/finished>")
        sys.exit(1)
    announce_next(sys.argv[1])
