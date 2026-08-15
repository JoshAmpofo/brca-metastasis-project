#!/usr/bin/env bash
#
# MASTER ORCHESTRATOR -- runs the entire pipeline end-to-end with one command.
#
# This does not reimplement anything: it calls the exact same phase-level scripts you
# already ran by hand while working through the guide, in the same order, wrapped in
# timed banners. Once every phase script below is implemented (see
# BRCA_Pipeline_Build_Spec.md), this is the "see how it all fits together" command.
#
# Usage:
#   ./run_full_pipeline.sh                # Path A (staged data), Tier 1 hardware, no GPU step
#   ./run_full_pipeline.sh --path-b        # full self-download instead of the staged package
#   ./run_full_pipeline.sh --skip-fetch    # skip data fetch/download (already done)
#   ./run_full_pipeline.sh --gpu-sensitivity   # advanced-compute -- adds the optional GPU comparison

set -euo pipefail
START_TIME=$(date +%s)

if ! python -c 'import lightgbm, pyarrow, shap, xgboost' >/dev/null 2>&1; then
  echo "ERROR: Required Python packages are unavailable in the active environment." >&2
  echo "Activate the project environment first: conda activate brca_cnv" >&2
  exit 1
fi

PATH_MODE="A"
SKIP_FETCH=false
GPU_FLAG=""

for arg in "$@"; do
  case $arg in
    --path-b) PATH_MODE="B" ;;
    --skip-fetch) SKIP_FETCH=true ;;
    --gpu-sensitivity) GPU_FLAG="--gpu-sensitivity" ;;
    *) echo "Unknown flag: $arg" >&2; exit 1 ;;
  esac
done

banner() {
  echo ""
  echo "============================================================"
  echo "  $1"
  echo "============================================================"
}

phase_start=$(date +%s)

if [ "$SKIP_FETCH" = false ]; then
  if [ "$PATH_MODE" = "A" ]; then
    banner "PHASE 1a -- Fetching staged dataset (Path A, default)"
    bash scripts/fetch_staged_package.sh
  else
    banner "PHASE 1a -- Downloading raw TCGA-BRCA data (Path B, builder route)"
    python src/utils/gdc_client.py --fetch
  fi
else
  echo "Skipping data fetch/download (--skip-fetch passed)"
fi

banner "PHASE 1b -- Preprocessing & QC"
if [ "$PATH_MODE" = "A" ]; then
  bash scripts/run_preprocessing_pipeline.sh --path-a
else
  bash scripts/run_preprocessing_pipeline.sh --path-b
fi
echo "Phase 1 complete in $(( $(date +%s) - phase_start ))s"

phase_start=$(date +%s)
banner "PHASE 2 -- CNV Discovery, Subtype Analysis & Feature Selection"
python src/run_phase2_complete.py
echo "Phase 2 complete in $(( $(date +%s) - phase_start ))s"

phase_start=$(date +%s)
banner "PHASE 3 -- Modeling: Classifiers, Survival, SHAP"
python src/run_phase3_complete.py $GPU_FLAG
echo "Phase 3 complete in $(( $(date +%s) - phase_start ))s"

TOTAL=$(( $(date +%s) - START_TIME ))
banner "PIPELINE COMPLETE -- total time ${TOTAL}s"
echo "Artifacts:"
echo "  data/processed/brca_integrated_v1.parquet"
echo "  data/processed/selected_features.json"
echo "  models/best_classifier.joblib, cox_model.joblib, shap_explainer.joblib, metrics.json"
echo ""
echo "NEXT  cd app && flask run                        -- explore predictions in the web app"
echo "NEXT  python src/make_manuscript_figures.py       -- regenerate publication figures"
echo "============================================================"
