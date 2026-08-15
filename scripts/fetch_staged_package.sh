#!/usr/bin/env bash
# STUDENT-SIDE, PATH A (default).
# Downloads the advanced-builder-published brca_integrated_v1.parquet and verifies its checksum.
# Must exit non-zero with a clear message if the checksum does not match.
set -euo pipefail
source "$(dirname "$0")/_pipeline_nav.sh"

on_exit() {
  local status=$?
  if [ "$status" -eq 0 ]; then
    announce_next "scripts/fetch_staged_package.sh"
  else
    echo "FAILED  Staged package was not installed (exit $status)" >&2
    echo "NEXT    Fix the error and retry, or use the Path B builder route shown above." >&2
  fi
}
trap on_exit EXIT

mapfile -t package_config < <(python - <<'PY'
from pathlib import Path
import yaml
cfg = yaml.safe_load(Path("config/config.yaml").read_text())
pkg = cfg.get("staged_package", {})
print(pkg.get("url") or "")
print(pkg.get("sha256") or "")
PY
)

URL="${package_config[0]:-}"
EXPECTED="${package_config[1]:-}"
DEST="data/processed/brca_integrated_v1.parquet"
TMP="data/processed/.brca_integrated_v1.parquet.download"

if [ -z "$URL" ] || [ -z "$EXPECTED" ]; then
  echo "Path A is not published yet: config.yaml requires staged_package.url and staged_package.sha256." >&2
  echo "Builder route: python src/utils/gdc_client.py --fetch, then bash scripts/run_preprocessing_pipeline.sh --path-b" >&2
  exit 1
fi

mkdir -p data/processed

if [ -f "$DEST" ]; then
  ACTUAL=$(sha256sum "$DEST" | awk '{print $1}')
  if [ "${ACTUAL,,}" = "${EXPECTED,,}" ]; then
    echo "[fetch] existing staged package already matches SHA-256; download skipped"
    exit 0
  fi
fi

rm -f "$TMP"
if [[ "$URL" == *"drive.google.com"* ]]; then
  gdown "$URL" -O "$TMP"
elif command -v curl >/dev/null 2>&1; then
  curl --fail --location --retry 3 --output "$TMP" "$URL"
elif command -v wget >/dev/null 2>&1; then
  wget --tries=3 --output-document="$TMP" "$URL"
else
  echo "Neither curl nor wget is available." >&2
  exit 1
fi

ACTUAL=$(sha256sum "$TMP" | awk '{print $1}')
if [ "${ACTUAL,,}" != "${EXPECTED,,}" ]; then
  rm -f "$TMP"
  echo "SHA-256 mismatch: expected $EXPECTED, received $ACTUAL. Partial file removed." >&2
  exit 1
fi

mv "$TMP" "$DEST"
echo "[fetch] verified staged package -> $DEST"
