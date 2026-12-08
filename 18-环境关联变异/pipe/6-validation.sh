#!/usr/bin/env bash
#* 6-validation — 与原始项目逐项比对
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
source "$PROJECT_ROOT/script/load_config.sh" "$PROJECT_ROOT/conf/6-validation.yaml"
cd "$PROJECT_ROOT"

mkdir -p "$CFG_PATHS_OUTPUT_RESULT" "$CFG_PATHS_TEMP"

set +u
source "$CFG_TOOLS_CONDA_SH"
conda activate "$CFG_TOOLS_CONDA_ENV"
set -u

"$CFG_TOOLS_PYTHON_BIN" python/6-1-compare_with_reference.py \
    --environment-variables "$CFG_PROJECT_ENVIRONMENT_VARIABLES" \
    --component-summary     "$CFG_PROJECT_COMPONENT_SUMMARY" \
    --association           "$CFG_PROJECT_ASSOCIATION" \
    --fitted-latent-dir     "$CFG_PROJECT_FITTED_LATENT_DIR" \
    --upstream-latent-dir   "$CFG_PROJECT_UPSTREAM_LATENT_DIR" \
    --reference-environment "$CFG_PROJECT_REFERENCE_ENVIRONMENT" \
    --reference-component   "$CFG_PROJECT_REFERENCE_COMPONENT" \
    --reference-association "$CFG_PROJECT_REFERENCE_ASSOCIATION" \
    --absolute-tolerance    "$CFG_SETTINGS_ABSOLUTE_TOLERANCE" \
    --relative-tolerance    "$CFG_SETTINGS_RELATIVE_TOLERANCE" \
    --report-out       "$CFG_PATHS_OUTPUT_RESULT/⭐6-1-validation_report.tsv" \
    --disagreement-out "$CFG_PATHS_OUTPUT_RESULT/6-2-disagreements.tsv"

echo "[OK] 6-validation finished."
