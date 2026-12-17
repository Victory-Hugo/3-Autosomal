#!/usr/bin/env bash

#* ============================================================
#* 依次运行全部步骤：0 提取输入（input/ 已存在时跳过）→ 1–7 绘图
#* ============================================================

set -euo pipefail
PIPE_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
for STEP in "$PIPE_DIR"/[0-9]-*.sh; do
    bash "$STEP"
done
echo "[OK] all steps finished."
