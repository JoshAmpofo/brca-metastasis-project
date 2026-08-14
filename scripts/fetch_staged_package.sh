#!/usr/bin/env bash
# STUDENT-SIDE, PATH A (default).
# Downloads the instructor-published brca_integrated_v1.parquet and verifies its checksum.
# Must exit non-zero with a clear message if the checksum does not match.
set -euo pipefail
source "$(dirname "$0")/_pipeline_nav.sh"

echo "TODO: implement download (gdown or wget) + sha256sum verification"
exit 1

# Once implemented, the last line of this script (after a successful download+verify)
# must be:
# announce_next "scripts/fetch_staged_package.sh"
