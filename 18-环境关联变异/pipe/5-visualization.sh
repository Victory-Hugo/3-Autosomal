#!/usr/bin/env bash
#* 5-visualization — 区域关联图
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
source "$PROJECT_ROOT/script/load_config.sh" "$PROJECT_ROOT/conf/5-visualization.yaml"
cd "$PROJECT_ROOT"

mkdir -p "$CFG_PATHS_OUTPUT_FIGURE" "$CFG_PATHS_TEMP"
export R_LIBS_USER="$PROJECT_ROOT/$CFG_TOOLS_R_LIBS"

"$CFG_TOOLS_RSCRIPT_BIN" R/5-1-region_plot.R \
    --association        "$CFG_PROJECT_ASSOCIATION" \
    --summary            "$CFG_PROJECT_SUMMARY" \
    --regions            "$CFG_PROJECT_REGIONS" \
    --genes              "$CFG_PROJECT_GENES" \
    --region-genotype    "$CFG_PROJECT_REGION_GENOTYPE" \
    --environment-matrix "$CFG_PROJECT_ENVIRONMENT_MATRIX" \
    --sample-site        "$CFG_PROJECT_SAMPLE_SITE" \
    --afm-dir            "$CFG_PATHS_AFM" \
    --threshold          "$CFG_SETTINGS_GENOME_WIDE_THRESHOLD" \
    --colour-leading     "$CFG_STYLE_COLOUR_LEADING" \
    --colour-other       "$CFG_STYLE_COLOUR_OTHER" \
    --colour-highlight   "$CFG_STYLE_COLOUR_HIGHLIGHT" \
    --page-width         "$CFG_STYLE_PAGE_WIDTH" \
    --page-height        "$CFG_STYLE_PAGE_HEIGHT" \
    --point-size         "$CFG_STYLE_POINT_SIZE" \
    --base-size          "$CFG_STYLE_BASE_SIZE" \
    --figure-out         "$CFG_PATHS_OUTPUT_FIGURE/⭐5-1-region_plot.pdf" \
    --data-out           "$CFG_PATHS_OUTPUT_FIGURE/⭐5-1-region_plot.tsv"

echo "[OK] 5-visualization finished."
