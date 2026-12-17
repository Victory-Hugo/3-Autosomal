#!/usr/bin/env bash

#* ============================================================
#* 加载 TOML conf 为 CFG_<SECTION>_<KEY> 变量，并提供路径与工具解析函数
#* 解析器为同目录 load_config.py；可用 PYTHON_BIN 指定解释器
#* ============================================================

if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
    echo "[ERROR] Source this script: source script/load_config.sh <conf.toml>" >&2
    exit 1
fi

#* 相对路径以项目根为基准
resolve_path() {
    local root
    root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
    [[ "$1" = /* ]] && printf '%s\n' "$1" || printf '%s\n' "$root/$1"
}

#* 命令名经 PATH 查找，路径须可执行；输出可执行文件绝对路径
require_tool() {
    local exe
    if [[ "$1" == */* ]]; then exe=$(resolve_path "$1"); else exe=$(command -v "$1" || true); fi
    [[ -n "$exe" && -x "$exe" ]] || { echo "[ERROR] Tool not found: $1" >&2; return 1; }
    printf '%s\n' "$exe"
}

#* 解析 conf：load_config.py 输出已转义的 export 语句
_cfg_py=$(require_tool "${PYTHON_BIN:-python3}") || return 1
_cfg_text=$("$_cfg_py" "$(dirname "${BASH_SOURCE[0]}")/load_config.py" "${1:-}") || return 1
eval "$_cfg_text"
unset _cfg_py _cfg_text
