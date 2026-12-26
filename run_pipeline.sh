#!/bin/bash
set -euo pipefail
cd "${PROJECT_ROOT:-$(dirname "$0")}"
config=${1:-config/seaad.json}
case ${2:-all} in
 all) python3 scripts/pseudobulk.py "$config"; Rscript scripts/analyze.R "$config"; python3 scripts/rhythm.py "$config";;
 pseudobulk) python3 scripts/pseudobulk.py "$config";;
 analyze) Rscript scripts/analyze.R "$config";;
 rhythm) python3 scripts/rhythm.py "$config";;
 *) exit 2;;
esac
