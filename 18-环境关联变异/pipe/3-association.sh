#!/usr/bin/env bash
#* 3-association — 区域内逐变异的 LFMM 2 关联检验与实现核对
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
source "$PROJECT_ROOT/script/load_config.sh" "$PROJECT_ROOT/conf/3-association.yaml"
cd "$PROJECT_ROOT"

mkdir -p "$CFG_PATHS_OUTPUT_RESULT" "$CFG_PATHS_TEMP"

set +u
source "$CFG_TOOLS_CONDA_SH"
conda activate "$CFG_TOOLS_CONDA_ENV"
set -u
export R_LIBS_USER="$PROJECT_ROOT/$CFG_TOOLS_R_LIBS"
export OPENBLAS_NUM_THREADS="$CFG_RUNTIME_BLAS_THREADS"
export OMP_NUM_THREADS="$CFG_RUNTIME_BLAS_THREADS"

#* =====3-1 分块关联检验=====
"$CFG_TOOLS_PYTHON_BIN" python/3-1-association_scan.py \
    --region-genotype    "$CFG_PROJECT_REGION_GENOTYPE" \
    --environment-matrix "$CFG_PROJECT_ENVIRONMENT_MATRIX" \
    --latent-factor-dir  "$CFG_PROJECT_LATENT_FACTOR_DIR" \
    --estimates          "$CFG_PROJECT_ESTIMATES" \
    --block-size         "$CFG_SETTINGS_BLOCK_SIZE" \
    --npz-out            "$CFG_PATHS_TEMP/region.association.npz"

#* =====3-2 lfmm 官方实现的参考统计量=====
"$CFG_TOOLS_RSCRIPT_BIN" R/3-2-reference_lfmm_test.R \
    --region-genotype    "$CFG_PROJECT_REGION_GENOTYPE" \
    --environment-matrix "$CFG_PROJECT_ENVIRONMENT_MATRIX" \
    --latent-factor-dir  "$CFG_PROJECT_LATENT_FACTOR_DIR" \
    --estimates          "$CFG_PROJECT_ESTIMATES" \
    --reference-out      "$CFG_PATHS_TEMP/region.reference.tsv"

#* =====3-3 分块实现与官方实现的一致性核对=====
"$CFG_TOOLS_PYTHON_BIN" python/3-3-check_implementation.py \
    --npz       "$CFG_PATHS_TEMP/region.association.npz" \
    --reference "$CFG_PATHS_TEMP/region.reference.tsv" \
    --tolerance "$CFG_SETTINGS_TOLERANCE" \
    --table-out "$CFG_PATHS_OUTPUT_RESULT/⭐3-1-implementation_check.tsv"

echo "[OK] 3-association finished."
