#!/usr/bin/env bash
# Bash wrapper around src/utils/pipeline_nav.py, so .sh scripts announce their
# "what's next" message using the SAME PIPELINE_STEPS list as every Python script --
# one source of truth, not a duplicated list per language.
#
# Usage from any script: source "$(dirname "$0")/_pipeline_nav.sh"; announce_next "scripts/my_script.sh"

announce_next() {
  python3 "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/src/utils/pipeline_nav.py" "$1"
}
