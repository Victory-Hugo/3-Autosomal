#!/usr/bin/env bash

#* ============================================================
#* Step 5. 基因组结构注释轨道图
#* ============================================================

set -euo pipefail

#* 加载同名 conf
PROJECT_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
STEP=$(basename "${BASH_SOURCE[0]}" .sh)
source "$PROJECT_ROOT/script/load_config.sh" "$PROJECT_ROOT/conf/$STEP.toml"

RSCRIPT_BIN=$(require_tool "$CFG_TOOLS_RSCRIPT_BIN")
PDFTOPPM_BIN=$(require_tool "$CFG_TOOLS_PDFTOPPM_BIN")
MODULE_5_1=$(resolve_path "$CFG_TOOLS_MODULE_5_1")
TEMP=$(resolve_path "$CFG_PATHS_TEMP_DIR")
OUTPUT=$(resolve_path "$CFG_PATHS_OUTPUT_DIR")
LOG=$(resolve_path "$CFG_PATHS_LOG")
NAME="$CFG_SETTINGS_FIGURE_NAME"
mkdir -p "$TEMP" "$OUTPUT" "$(dirname "$LOG")"

# 绘图：先写入 temp/，成功后再移入 output/
cd "$TEMP"
"$RSCRIPT_BIN" "$MODULE_5_1" \
    --gene="$(resolve_path "$CFG_PATHS_GENE")" \
    --exon="$(resolve_path "$CFG_PATHS_EXON")" \
    --locus="$(resolve_path "$CFG_PATHS_LOCUS")" \
    --candidate-variant="$(resolve_path "$CFG_PATHS_CANDIDATE_VARIANT")" \
    --font-dir="$(resolve_path "$CFG_PATHS_FONT_DIR")" \
    --output="$TEMP/$NAME.pdf" \
    --loci="$CFG_SETTINGS_LOCI" \
    --column-ratio="$CFG_SETTINGS_COLUMN_RATIO" \
    --page-width="$CFG_SETTINGS_PAGE_WIDTH" \
    --panel-height="$CFG_SETTINGS_PANEL_HEIGHT" \
    --highlight-gene="$CFG_SETTINGS_HIGHLIGHT_GENE" 2>&1 | tee "$LOG"
"$PDFTOPPM_BIN" -png -r "$CFG_SETTINGS_PNG_RESOLUTION" -singlefile "$TEMP/$NAME.pdf" "$TEMP/$NAME"
mv "$TEMP/$NAME.pdf" "$TEMP/$NAME.png" "$OUTPUT/"
echo "[OK] $STEP finished."
