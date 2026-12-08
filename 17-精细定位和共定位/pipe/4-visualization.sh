#!/usr/bin/env bash
#* 4-visualization — 区域关联图
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
source "$PROJECT_ROOT/script/load_config.sh" "$PROJECT_ROOT/conf/4-visualization.yaml"
cd "$PROJECT_ROOT"

mkdir -p "$CFG_PATHS_OUTPUT_FIGURE"

"$CFG_TOOLS_RSCRIPT_BIN" R/4-1-region_plot.R \
    --finemapping-variants    "$CFG_PROJECT_FINEMAPPING_VARIANTS" \
    --susie-variants          "$CFG_PROJECT_SUSIE_VARIANTS" \
    --colocalization-summary  "$CFG_PROJECT_COLOCALIZATION_SUMMARY" \
    --colocalization-variants "$CFG_PROJECT_COLOCALIZATION_VARIANTS" \
    --genes                   "$CFG_PROJECT_GENES" \
    --region                  "$CFG_PROJECT_REGION" \
    --afm-dir                 "$CFG_PATHS_AFM" \
    --threshold               "$CFG_SETTINGS_GENOME_WIDE_THRESHOLD" \
    --colour-external         "$CFG_STYLE_COLOUR_EXTERNAL" \
    --colour-environment      "$CFG_STYLE_COLOUR_ENVIRONMENT" \
    --colour-highlight        "$CFG_STYLE_COLOUR_HIGHLIGHT" \
    --page-width              "$CFG_STYLE_PAGE_WIDTH" \
    --page-height             "$CFG_STYLE_PAGE_HEIGHT" \
    --point-size              "$CFG_STYLE_POINT_SIZE" \
    --base-size               "$CFG_STYLE_BASE_SIZE" \
    --figure-out              "$CFG_PATHS_OUTPUT_FIGURE/⭐4-1-region_plot.pdf" \
    --data-out                "$CFG_PATHS_OUTPUT_FIGURE/⭐4-1-region_plot.tsv"

echo "[OK] 4-visualization finished."
