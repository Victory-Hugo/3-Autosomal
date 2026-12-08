#!/usr/bin/env bash
#* 1-environment — 环境变量矩阵与环境主成分
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
source "$PROJECT_ROOT/script/load_config.sh" "$PROJECT_ROOT/conf/1-environment.yaml"
cd "$PROJECT_ROOT"

mkdir -p "$CFG_PATHS_OUTPUT_RESULT" "$CFG_PATHS_OUTPUT_FIGURE" "$CFG_PATHS_TEMP"

set +u
source "$CFG_TOOLS_CONDA_SH"
conda activate "$CFG_TOOLS_CONDA_ENV"
set -u
export R_LIBS_USER="$PROJECT_ROOT/$CFG_TOOLS_R_LIBS"

#* =====1-1 构建并标准化环境变量矩阵=====
"$CFG_TOOLS_PYTHON_BIN" python/1-1-build_environment.py \
    --environment-table "$CFG_PROJECT_ENVIRONMENT_TABLE" \
    --sample-order      "$CFG_PROJECT_SAMPLE_ORDER" \
    --sheet-main        "$CFG_SETTINGS_SHEET_MAIN" \
    --sheet-distance    "$CFG_SETTINGS_SHEET_DISTANCE" \
    --variables         "$CFG_SETTINGS_VARIABLES" \
    --component-prefix  "$CFG_SETTINGS_COMPONENT_PREFIX" \
    --component-minimum-variance "$CFG_SETTINGS_COMPONENT_MINIMUM_VARIANCE" \
    --matrix-out    "$CFG_PATHS_TEMP/environment_matrix.tsv" \
    --site-out      "$CFG_PATHS_TEMP/sample_site.tsv" \
    --long-out      "$CFG_PATHS_OUTPUT_RESULT/⭐1-1-environment_variables.tsv" \
    --component-out "$CFG_PATHS_OUTPUT_RESULT/⭐1-2-environmental_pc_summary.tsv"

#* =====1-2 环境变量分布与相关性=====
"$CFG_TOOLS_RSCRIPT_BIN" R/1-2-plot_environment.R \
    --long       "$CFG_PATHS_OUTPUT_RESULT/⭐1-1-environment_variables.tsv" \
    --afm-dir    "$CFG_PATHS_AFM" \
    --figure-dir "$CFG_PATHS_OUTPUT_FIGURE"

echo "[OK] 1-environment finished."
