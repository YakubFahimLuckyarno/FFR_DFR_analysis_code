#!/usr/bin/env bash
# Reproduce all results and figures. Run from the repository root.
set -euo pipefail
python analysis/01_prepare_data.py
python analysis/02_paired_analysis.py
Rscript analysis/03_glmm_equivalence.R derived/trial_level_analyzed.csv results/glmm
Rscript analysis/04_glmm_sensitivity_all.R
python analysis/05_make_figures.py
echo "Done: see results/ and figures/"
