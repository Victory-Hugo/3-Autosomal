#!/usr/bin/env bash
#* 2-finemapping_SuSiE — 多因果变异精细定位
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
source "$PROJECT_ROOT/script/load_config.sh" "$PROJECT_ROOT/conf/2-finemapping_SuSiE.yaml"
cd "$PROJECT_ROOT"

mkdir -p "$CFG_PATHS_OUTPUT_RESULT" "$CFG_PATHS_TEMP"

set +u
source "$CFG_TOOLS_CONDA_SH"
conda activate "$CFG_TOOLS_CONDA_ENV"
set -u

"$CFG_TOOLS_RSCRIPT_BIN" R/2-1-finemap_susie.R \
    --finemapping-variants "$CFG_PROJECT_FINEMAPPING_VARIANTS" \
    --dosage               "$CFG_PROJECT_DOSAGE" \
    --latent-factor        "$CFG_PROJECT_LATENT_FACTOR" \
    --estimates            "$CFG_PROJECT_ESTIMATES" \
    --single-effects       "$CFG_SETTINGS_SINGLE_EFFECTS" \
    --coverage             "$CFG_SETTINGS_COVERAGE" \
    --minimum-correlation  "$CFG_SETTINGS_MINIMUM_CORRELATION" \
    --random-seed          "$CFG_SETTINGS_RANDOM_SEED" \
    --variant-out          "$CFG_PATHS_OUTPUT_RESULT/⭐2-1-susie_variants.tsv" \
    --credible-out         "$CFG_PATHS_OUTPUT_RESULT/⭐2-2-susie_credible_sets.tsv"

echo "[OK] 2-finemapping_SuSiE finished."
