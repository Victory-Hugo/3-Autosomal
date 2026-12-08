#!/usr/bin/env bash
#* 全流程总控：按步骤顺序执行，每一步只读取同名配置
#* 不带参数运行全部步骤，带步骤名只运行该步骤
set -euo pipefail

PROJECT_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
cd "$PROJECT_ROOT"
mkdir -p log

STEP="${1:-all}"

run_step() {
    local name="$1"
    echo "[STEP] $name"
    bash "$PROJECT_ROOT/pipe/${name}.sh" 2>&1 | tee "$PROJECT_ROOT/log/${name}.log"
}

if [[ "$STEP" == "all" ]]; then
    run_step 1-environment
    run_step 2-latent_factor
    run_step 3-association
    run_step 4-calibration
    run_step 5-visualization
    run_step 6-validation
else
    run_step "$STEP"
fi

echo "[OK] run_pipeline finished: $STEP"
