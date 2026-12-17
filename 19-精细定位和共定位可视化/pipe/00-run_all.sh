#!/usr/bin/env bash

#* ============================================================
#* 依次运行绘图步骤 1–7
#* ============================================================

set -euo pipefail
PIPE_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
for STEP in "$PIPE_DIR"/[0-9]-*.sh; do
    bash "$STEP"
done
echo "[OK] all steps finished."
