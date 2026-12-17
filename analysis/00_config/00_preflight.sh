#!/usr/bin/env bash
# Verifies the integrity of the files shipped in this release.
#   bash analysis/00_config/00_preflight.sh
#
# This checks the released tables (curated + analysis-input + S1/S2): presence,
# SHA256, headers and row totals, and reports -- without failing -- inputs that
# are documented as external / not bundled (derived files under data/analysis_data,
# family trees, non-redistributable upstream sources). It is a FILE-LEVEL check
# only: no scientific analysis is executed and no module is reproduced end-to-end.
# External inputs are detailed in docs/EXTERNAL_INPUTS.md and
# docs/REPRODUCIBILITY.md. The executables listed at the end are needed only by
# optional scripts that rebuild trees from raw, non-redistributed sequences.
set -euo pipefail
source "$(dirname "$0")/00_paths.sh"
cd "$REPO_ROOT"
Rscript "$ANALYSIS_ROOT/00_config/00_preflight.R"
python3 "$ANALYSIS_ROOT/00_config/00_python_preflight.py"

echo
echo "Optional executables (phylogeny / selection rebuilding only; NOT required for the released chain):"
for x in cd-hit mafft trimal iqtree3 iqtree hmmsearch hmmfetch hyphy HYPHYMPI mpirun; do
  printf '  %-10s %s\n' "$x" "$(command -v "$x" 2>/dev/null || echo 'not found')"
done
printf '\nPreflight PASS\n'
