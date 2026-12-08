#!/usr/bin/env bash
#* 4-calibration — 膨胀因子校准、显著性判定与候选区域
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
source "$PROJECT_ROOT/script/load_config.sh" "$PROJECT_ROOT/conf/4-calibration.yaml"
cd "$PROJECT_ROOT"

mkdir -p "$CFG_PATHS_OUTPUT_RESULT" "$CFG_PATHS_TEMP"

set +u
source "$CFG_TOOLS_CONDA_SH"
conda activate "$CFG_TOOLS_CONDA_ENV"
set -u

#* =====4-1 膨胀因子校准与显著性判定=====
"$CFG_TOOLS_PYTHON_BIN" python/4-1-calibrate_associations.py \
    --npz       "$CFG_PROJECT_ASSOCIATION_NPZ" \
    --estimates "$CFG_PROJECT_ESTIMATES" \
    --genome-wide-threshold "$CFG_SETTINGS_GENOME_WIDE_THRESHOLD" \
    --region-window         "$CFG_SETTINGS_REGION_WINDOW" \
    --association-out "$CFG_PATHS_OUTPUT_RESULT/⭐4-1-region_association.tsv.gz" \
    --significant-out "$CFG_PATHS_OUTPUT_RESULT/⭐4-2-significant_associations.tsv" \
    --summary-out     "$CFG_PATHS_OUTPUT_RESULT/4-3-calibration_summary.tsv" \
    --region-out      "$CFG_PATHS_TEMP/candidate_regions.tsv"

#* =====4-2 候选区域基因注释=====
"$CFG_TOOLS_PYTHON_BIN" python/4-2-annotate_regions.py \
    --regions   "$CFG_PATHS_TEMP/candidate_regions.tsv" \
    --genes     "$CFG_PROJECT_GENES" \
    --flank     "$CFG_SETTINGS_GENE_FLANK" \
    --table-out "$CFG_PATHS_OUTPUT_RESULT/⭐4-4-candidate_regions.tsv"

echo "[OK] 4-calibration finished."
