#!/usr/bin/env bash
# Orchestrates preprocess_*.py -> integrate_data.py -> build_qc_report.py, in order,
# printing step timings. On Path A (staged data already present) this effectively only
# needs to run build_qc_report.py; on Path B it runs the full preprocessing chain.
set -euo pipefail
source "$(dirname "$0")/_pipeline_nav.sh"

echo "TODO: implement orchestration with timing output per step"
exit 1

# Once implemented, the last line of this script must be:
# announce_next "scripts/run_preprocessing_pipeline.sh"
