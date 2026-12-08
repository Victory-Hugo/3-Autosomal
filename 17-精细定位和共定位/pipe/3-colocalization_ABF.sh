#!/usr/bin/env bash
#* 3-colocalization_ABF — 与外部人群关联研究的共定位
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
source "$PROJECT_ROOT/script/load_config.sh" "$PROJECT_ROOT/conf/3-colocalization_ABF.yaml"
cd "$PROJECT_ROOT"

mkdir -p "$CFG_PATHS_OUTPUT_RESULT" "$CFG_PATHS_TEMP"

set +u
source "$CFG_TOOLS_CONDA_SH"
conda activate "$CFG_TOOLS_CONDA_ENV"
set -u

"$CFG_TOOLS_RSCRIPT_BIN" R/3-1-colocalize_abf.R \
    --finemapping-variants    "$CFG_PROJECT_FINEMAPPING_VARIANTS" \
    --trait-manifest          "$CFG_PROJECT_TRAIT_MANIFEST" \
    --region                  "$CFG_PROJECT_REGION" \
    --estimates               "$CFG_PROJECT_ESTIMATES" \
    --prior-one               "$CFG_SETTINGS_PRIOR_ONE" \
    --prior-two               "$CFG_SETTINGS_PRIOR_TWO" \
    --prior-shared            "$CFG_SETTINGS_PRIOR_SHARED" \
    --screening-threshold     "$CFG_SETTINGS_SCREENING_THRESHOLD" \
    --variant-store-threshold "$CFG_SETTINGS_VARIANT_STORE_THRESHOLD" \
    --summary-out             "$CFG_PATHS_OUTPUT_RESULT/⭐3-1-colocalization_summary.tsv" \
    --variant-out             "$CFG_PATHS_OUTPUT_RESULT/⭐3-2-colocalization_variants.tsv" \
    --harmonisation-out       "$CFG_PATHS_OUTPUT_RESULT/3-3-harmonisation_quality_control.tsv"

echo "[OK] 3-colocalization_ABF finished."
