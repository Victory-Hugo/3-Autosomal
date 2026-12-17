#!/usr/bin/env python3

#* ============================================================
#* 解析 TOML conf，输出 shell 可 eval 的 export CFG_<SECTION>_<KEY>=<value>
#* Python >= 3.11 使用标准库 tomllib；更早版本回退到 tomli（pip install tomli）
#* ============================================================

import re
import shlex
import sys

try:
    import tomllib
except ModuleNotFoundError:
    try:
        import tomli as tomllib
    except ModuleNotFoundError:
        sys.exit(
            "[ERROR] No TOML parser: need Python >= 3.11, or `pip install tomli` "
            f"for {sys.executable} (Python {sys.version.split()[0]})"
        )

NAME = re.compile(r"^[A-Za-z0-9_-]+$")


def to_shell(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (str, int, float)):
        return str(value)
    raise TypeError(type(value).__name__)


def main(conf_path):
    with open(conf_path, "rb") as fh:
        conf = tomllib.load(fh)

    lines = []
    for section, table in conf.items():
        if not isinstance(table, dict):
            sys.exit(f"[ERROR] {conf_path}: top-level key '{section}' must be a [section]")
        for key, value in table.items():
            if not (NAME.match(section) and NAME.match(key)):
                sys.exit(f"[ERROR] {conf_path}: invalid name '{section}.{key}'")
            try:
                text = to_shell(value)
            except TypeError as err:
                sys.exit(f"[ERROR] {conf_path}: '{section}.{key}' must be a scalar, got {err}")
            var = f"CFG_{section}_{key}".upper().replace("-", "_")
            lines.append(f"export {var}={shlex.quote(text)}")
    print("\n".join(lines))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: load_config.py <conf.toml>")
    try:
        main(sys.argv[1])
    except (OSError, tomllib.TOMLDecodeError) as err:
        sys.exit(f"[ERROR] {sys.argv[1]}: {err}")
