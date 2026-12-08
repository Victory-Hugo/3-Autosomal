#!/usr/bin/env bash
#* 2-latent_factor — 潜在因子数目确定与 Ridge LFMM 2 拟合
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
source "$PROJECT_ROOT/script/load_config.sh" "$PROJECT_ROOT/conf/2-latent_factor.yaml"
cd "$PROJECT_ROOT"

mkdir -p "$CFG_PATHS_OUTPUT_RESULT" "$CFG_PATHS_OUTPUT_FIGURE" "$CFG_PATHS_TEMP"

set +u
source "$CFG_TOOLS_CONDA_SH"
conda activate "$CFG_TOOLS_CONDA_ENV"
set -u
export R_LIBS_USER="$PROJECT_ROOT/$CFG_TOOLS_R_LIBS"
export OPENBLAS_NUM_THREADS="$CFG_RUNTIME_BLAS_THREADS"
export OMP_NUM_THREADS="$CFG_RUNTIME_BLAS_THREADS"

#* =====2-1 交叉验证与特征值碎石=====
"$CFG_TOOLS_RSCRIPT_BIN" R/2-1-select_k.R \
    --pruned-genotype    "$CFG_PROJECT_PRUNED_GENOTYPE" \
    --environment-matrix "$CFG_PROJECT_ENVIRONMENT_MATRIX" \
    --k-minimum          "$CFG_SETTINGS_K_MINIMUM" \
    --k-maximum          "$CFG_SETTINGS_K_MAXIMUM" \
    --lambda-ridge       "$CFG_SETTINGS_LAMBDA_RIDGE" \
    --folds              "$CFG_SETTINGS_CROSS_VALIDATION_FOLDS" \
    --mask-proportion    "$CFG_SETTINGS_CROSS_VALIDATION_MASK" \
    --variants           "$CFG_SETTINGS_CROSS_VALIDATION_VARIANTS" \
    --random-seed        "$CFG_SETTINGS_RANDOM_SEED" \
    --cross-validation-out "$CFG_PATHS_OUTPUT_RESULT/2-1-latent_factor_cross_validation.tsv" \
    --eigenvalue-out       "$CFG_PATHS_OUTPUT_RESULT/2-2-pruned_genotype_eigenvalues.tsv"

#* =====2-2 由交叉验证结果确定潜在因子数目=====
"$CFG_TOOLS_PYTHON_BIN" python/2-2-select_k_rule.py \
    --cross-validation "$CFG_PATHS_OUTPUT_RESULT/2-1-latent_factor_cross_validation.tsv" \
    --rule      "$CFG_SETTINGS_SELECTION_RULE" \
    --k-out     "$CFG_PATHS_TEMP/selected_k.txt" \
    --table-out "$CFG_PATHS_OUTPUT_RESULT/⭐2-3-latent_factor_selection.tsv"

#* =====2-3 逐环境变量拟合 Ridge LFMM 2=====
"$CFG_TOOLS_RSCRIPT_BIN" R/2-3-fit_latent_factors.R \
    --pruned-genotype    "$CFG_PROJECT_PRUNED_GENOTYPE" \
    --environment-matrix "$CFG_PROJECT_ENVIRONMENT_MATRIX" \
    --k-file             "$CFG_PATHS_TEMP/selected_k.txt" \
    --lambda-ridge       "$CFG_SETTINGS_LAMBDA_RIDGE" \
    --latent-dir         "$CFG_PATHS_TEMP/latent_factor" \
    --summary-out        "$CFG_PATHS_OUTPUT_RESULT/2-4-latent_factor_fit_summary.tsv"

#* =====2-4 交叉验证与碎石图=====
"$CFG_TOOLS_RSCRIPT_BIN" R/2-4-plot_latent_factor.R \
    --selection  "$CFG_PATHS_OUTPUT_RESULT/⭐2-3-latent_factor_selection.tsv" \
    --eigenvalue "$CFG_PATHS_OUTPUT_RESULT/2-2-pruned_genotype_eigenvalues.tsv" \
    --k-file     "$CFG_PATHS_TEMP/selected_k.txt" \
    --afm-dir    "$CFG_PATHS_AFM" \
    --figure-dir "$CFG_PATHS_OUTPUT_FIGURE"

echo "[OK] 2-latent_factor finished."
