#!/usr/bin/env bash
#* 5-validation — 与原始项目同一案例逐项比较
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
source "$PROJECT_ROOT/script/load_config.sh" "$PROJECT_ROOT/conf/5-validation.yaml"
cd "$PROJECT_ROOT"

mkdir -p "$CFG_PATHS_OUTPUT_RESULT" "$CFG_PATHS_TEMP"

set +u
source "$CFG_TOOLS_CONDA_SH"
conda activate "$CFG_TOOLS_CONDA_ENV"
set -u

"$CFG_TOOLS_PYTHON_BIN" python/5-1-compare_with_reference.py \
    --finemapping-variants    "$CFG_PROJECT_FINEMAPPING_VARIANTS" \
    --finemapping-region      "$CFG_PROJECT_FINEMAPPING_REGION" \
    --colocalization-summary  "$CFG_PROJECT_COLOCALIZATION_SUMMARY" \
    --colocalization-variants "$CFG_PROJECT_COLOCALIZATION_VARIANTS" \
    --harmonisation           "$CFG_PROJECT_HARMONISATION" \
    --susie-credible-sets     "$CFG_PROJECT_SUSIE_CREDIBLE_SETS" \
    --reference-region        "$CFG_PROJECT_REFERENCE_REGION" \
    --reference-variant       "$CFG_PROJECT_REFERENCE_VARIANT" \
    --relative-tolerance      "$CFG_SETTINGS_RELATIVE_TOLERANCE" \
    --absolute-tolerance      "$CFG_SETTINGS_ABSOLUTE_TOLERANCE" \
    --report-out              "$CFG_PATHS_OUTPUT_RESULT/⭐5-1-validation_report.tsv" \
    --difference-out          "$CFG_PATHS_OUTPUT_RESULT/5-2-disagreements.tsv"

echo "[OK] 5-validation finished."
