#!/usr/bin/env bash
# Orchestrates preprocess_*.py -> integrate_data.py -> build_qc_report.py, in order,
# printing step timings. On Path A (staged data already present) this effectively only
# needs to run build_qc_report.py; on Path B it runs the full preprocessing chain.
set -euo pipefail
source "$(dirname "$0")/_pipeline_nav.sh"

on_exit() {
  local status=$?
  if [ "$status" -eq 0 ]; then
    echo ""
    echo "============================================================"
    echo "DONE  Phase 1 preprocessing, integration, and QC"
    echo "NEXT  python src/run_phase2_complete.py  -- Run Phase 2 end-to-end"
    echo "============================================================"
  else
    echo "FAILED  Phase 1 preprocessing/QC stopped (exit $status)" >&2
    echo "NEXT    Fix the labeled failing step above, then rerun this command." >&2
  fi
}
trap on_exit EXIT

MODE="auto"
for arg in "$@"; do
  case "$arg" in
    --path-a) MODE="A" ;;
    --path-b) MODE="B" ;;
    *) echo "Unknown flag: $arg (expected --path-a or --path-b)" >&2; exit 2 ;;
  esac
done

run_step() {
  local label="$1"
  shift
  local started
  started=$(date +%s)
  echo ""
  echo "============================================================"
  echo "  $label"
  echo "============================================================"
  "$@"
  echo "[timing] $label completed in $(( $(date +%s) - started ))s"
}

if [ "$MODE" = "auto" ]; then
  if [ -f data/processed/brca_integrated_v1.parquet ]; then
    MODE="A"
  else
    MODE="B"
  fi
fi

if [ "$MODE" = "A" ]; then
  if [ ! -f data/processed/brca_integrated_v1.parquet ]; then
    echo "Path A requires data/processed/brca_integrated_v1.parquet." >&2
    echo "Run bash scripts/fetch_staged_package.sh first." >&2
    exit 1
  fi
  run_step "Phase 1 QC (staged Path A dataset)" python src/build_qc_report.py
else
  run_step "CNV preprocessing" python src/preprocess_cnv.py
  run_step "RNA-Seq preprocessing" python src/preprocess_rnaseq.py
  run_step "Clinical preprocessing" python src/preprocess_clinical.py
  run_step "RPPA conversion" python src/convert_proteomics.py
  run_step "RPPA preprocessing" python src/preprocess_proteomics.py
  run_step "Four-assay integration" python src/integrate_data.py
  run_step "Integrated dataset QC" python src/build_qc_report.py
fi
