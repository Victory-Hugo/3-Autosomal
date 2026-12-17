#!/usr/bin/env bash

#* ============================================================
#* Step 2. GWAS 表型共定位区域关联图
#* ============================================================

set -euo pipefail

#* 加载同名 conf
PROJECT_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
STEP=$(basename "${BASH_SOURCE[0]}" .sh)
source "$PROJECT_ROOT/script/load_config.sh" "$PROJECT_ROOT/conf/$STEP.toml"

RSCRIPT_BIN=$(require_tool "$CFG_TOOLS_RSCRIPT_BIN")
PDFTOPPM_BIN=$(require_tool "$CFG_TOOLS_PDFTOPPM_BIN")
MODULE_2_1=$(resolve_path "$CFG_TOOLS_MODULE_2_1")
TEMP=$(resolve_path "$CFG_PATHS_TEMP_DIR")
OUTPUT=$(resolve_path "$CFG_PATHS_OUTPUT_DIR")
LOG=$(resolve_path "$CFG_PATHS_LOG")
NAME="$CFG_SETTINGS_FIGURE_NAME"
mkdir -p "$TEMP" "$OUTPUT" "$(dirname "$LOG")"

# 绘图：先写入 temp/，成功后再移入 output/
cd "$TEMP"
"$RSCRIPT_BIN" "$MODULE_2_1" \
    --gwas-association="$(resolve_path "$CFG_PATHS_GWAS_ASSOCIATION")" \
    --gwas-colocalization="$(resolve_path "$CFG_PATHS_GWAS_COLOCALIZATION")" \
    --locus="$(resolve_path "$CFG_PATHS_LOCUS")" \
    --candidate-variant="$(resolve_path "$CFG_PATHS_CANDIDATE_VARIANT")" \
    --font-dir="$(resolve_path "$CFG_PATHS_FONT_DIR")" \
    --output="$TEMP/$NAME.pdf" \
    --loci="$CFG_SETTINGS_LOCI" \
    --column-ratio="$CFG_SETTINGS_COLUMN_RATIO" \
    --page-width="$CFG_SETTINGS_PAGE_WIDTH" \
    --panel-height="$CFG_SETTINGS_PANEL_HEIGHT" \
    --threshold="$CFG_SETTINGS_THRESHOLD" 2>&1 | tee "$LOG"
"$PDFTOPPM_BIN" -png -r "$CFG_SETTINGS_PNG_RESOLUTION" -singlefile "$TEMP/$NAME.pdf" "$TEMP/$NAME"
mv "$TEMP/$NAME.pdf" "$TEMP/$NAME.png" "$OUTPUT/"
echo "[OK] $STEP finished."
