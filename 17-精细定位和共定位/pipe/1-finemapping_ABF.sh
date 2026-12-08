#!/usr/bin/env bash
#* 1-finemapping_ABF — 单因果变异近似贝叶斯因子精细定位
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
source "$PROJECT_ROOT/script/load_config.sh" "$PROJECT_ROOT/conf/1-finemapping_ABF.yaml"
cd "$PROJECT_ROOT"

mkdir -p "$CFG_PATHS_OUTPUT_RESULT" "$CFG_PATHS_TEMP"

set +u
source "$CFG_TOOLS_CONDA_SH"
conda activate "$CFG_TOOLS_CONDA_ENV"
set -u

"$CFG_TOOLS_RSCRIPT_BIN" R/1-1-finemap_abf.R \
    --statistics       "$CFG_PROJECT_STATISTICS" \
    --region           "$CFG_PROJECT_REGION" \
    --estimates        "$CFG_PROJECT_ESTIMATES" \
    --prior-causal     "$CFG_SETTINGS_PRIOR_CAUSAL" \
    --coverage         "$CFG_SETTINGS_COVERAGE" \
    --calibration-mode "$CFG_SETTINGS_CALIBRATION_MODE" \
    --variant-out      "$CFG_PATHS_OUTPUT_RESULT/⭐1-1-finemapping_variants.tsv" \
    --region-out       "$CFG_PATHS_OUTPUT_RESULT/⭐1-2-region_summary.tsv"

echo "[OK] 1-finemapping_ABF finished."
