#!/bin/bash
# Runs every analysis script in numerical order; each console log is written to
# 03_analysis/logs/. Stops at the first failure.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
mkdir -p 03_analysis/logs

for script in 03_analysis/scripts/[0-9]*.R; do
  name=$(basename "$script" .R)
  echo "== $name"
  Rscript "$script" > "03_analysis/logs/${name}.log" 2>&1 ||
    { echo "FAILED: see 03_analysis/logs/${name}.log" >&2; exit 1; }
done
echo "Done. Figures are in 04_results/figures/."
