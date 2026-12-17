#!/usr/bin/env bash

#* ============================================================
#* Step 7. 细胞类型特异性调控靶基因、caQTL / eQTL 共定位及 CMS 综合热图
#* ============================================================

set -euo pipefail

#* 加载同名 conf
PROJECT_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
STEP=$(basename "${BASH_SOURCE[0]}" .sh)
source "$PROJECT_ROOT/script/load_config.sh" "$PROJECT_ROOT/conf/$STEP.toml"

RSCRIPT_BIN=$(require_tool "$CFG_TOOLS_RSCRIPT_BIN")
PDFTOPPM_BIN=$(require_tool "$CFG_TOOLS_PDFTOPPM_BIN")
MODULE_7_1=$(resolve_path "$CFG_TOOLS_MODULE_7_1")
TEMP=$(resolve_path "$CFG_PATHS_TEMP_DIR")
OUTPUT=$(resolve_path "$CFG_PATHS_OUTPUT_DIR")
LOG=$(resolve_path "$CFG_PATHS_LOG")
NAME="$CFG_SETTINGS_FIGURE_NAME"
mkdir -p "$TEMP" "$OUTPUT" "$(dirname "$LOG")"

# 绘图：先写入 temp/，成功后再移入 output/
cd "$TEMP"
"$RSCRIPT_BIN" "$MODULE_7_1" \
    --matrix="$(resolve_path "$CFG_PATHS_MATRIX")" \
    --column="$(resolve_path "$CFG_PATHS_COLUMN")" \
    --row="$(resolve_path "$CFG_PATHS_ROW")" \
    --cms="$(resolve_path "$CFG_PATHS_CMS")" \
    --font-dir="$(resolve_path "$CFG_PATHS_FONT_DIR")" \
    --output="$TEMP/$NAME.pdf" \
    --column-rot="$CFG_SETTINGS_COLUMN_ROT" 2>&1 | tee "$LOG"
"$PDFTOPPM_BIN" -png -r "$CFG_SETTINGS_PNG_RESOLUTION" -singlefile "$TEMP/$NAME.pdf" "$TEMP/$NAME"
mv "$TEMP/$NAME.pdf" "$TEMP/$NAME.png" "$OUTPUT/"
echo "[OK] $STEP finished."
