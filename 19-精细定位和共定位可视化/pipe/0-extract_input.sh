#!/usr/bin/env bash

#* ============================================================
#* Step 0. 从原项目冻结结果中提取最小绘图输入（原项目只读）
#* ============================================================

set -euo pipefail

#* 加载同名 conf
PROJECT_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
STEP=$(basename "${BASH_SOURCE[0]}" .sh)
source "$PROJECT_ROOT/script/load_config.sh" "$PROJECT_ROOT/conf/$STEP.toml"

RSCRIPT_BIN=$(require_tool "$CFG_TOOLS_RSCRIPT_BIN")
MODULE_0_1=$(resolve_path "$CFG_TOOLS_MODULE_0_1")
INPUT=$(resolve_path "$CFG_PATHS_INPUT_DIR")
TEMP=$(resolve_path "$CFG_PATHS_TEMP_DIR")
LOG=$(resolve_path "$CFG_PATHS_LOG")
mkdir -p "$TEMP" "$INPUT" "$(dirname "$LOG")"

# input/ 为本仓库只读输入：已存在且不要求重算时直接复用
if [[ "$CFG_RUNTIME_OVERWRITE" != "true" && -s "$INPUT/1-environment_association.tsv" && -s "$INPUT/7-cell_matrix.tsv" ]]; then
    echo "[SKIP] $STEP: input/ already extracted"
    exit 0
fi

"$RSCRIPT_BIN" "$MODULE_0_1" \
    --case-dir="$CFG_PATHS_CASE_DIR" \
    --figure-d-dir="$CFG_PATHS_FIGURE_D_DIR" \
    --cms-file="$CFG_PATHS_CMS_FILE" \
    --output-dir="$TEMP" \
    --locus="$CFG_SETTINGS_LOCUS" \
    --case-id="$CFG_SETTINGS_CASE_ID" \
    --gwas-series="$CFG_SETTINGS_GWAS_SERIES" \
    --gwas-trait="$CFG_SETTINGS_GWAS_TRAIT" \
    --gwas-source="$CFG_SETTINGS_GWAS_SOURCE" \
    --qtl-track="$CFG_SETTINGS_QTL_TRACK" \
    --p-threshold="$CFG_SETTINGS_P_THRESHOLD" \
    --pp-threshold="$CFG_SETTINGS_PP_THRESHOLD" \
    --mass-threshold="$CFG_SETTINGS_MASS_THRESHOLD" \
    --shared-threshold="$CFG_SETTINGS_SHARED_THRESHOLD" 2>&1 | tee "$LOG"
mv "$TEMP"/*.tsv "$INPUT/"
echo "[OK] $STEP finished."
