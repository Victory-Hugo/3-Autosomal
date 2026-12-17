#!/usr/bin/env bash
#* ========================
#* 打包项目重要代码及文件
#* ========================

BASE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
DIRS=(conf pipe python R script)
FILENAME="$(date '+%Y-%m-%d-%H-%M-%S').zip"

# ==================== 输出目录 ====================

echo "项目目录：$BASE"
read -e -r -p "请输入 ZIP 文件的输出目录： " OUT_DIR

# 支持 ~ 路径
OUT_DIR="${OUT_DIR/#\~/$HOME}"

if [[ -z "$OUT_DIR" ]]; then
    echo "错误：输出目录不能为空。"
    exit 1
fi

mkdir -p -- "$OUT_DIR"
OUT_DIR=$(cd -- "$OUT_DIR" && pwd)
ZIP_FILE="$OUT_DIR/$FILENAME"

# ==================== 扫描文件 ====================

cd "$BASE"

shopt -s nullglob dotglob

TARGETS=()

for dir in "${DIRS[@]}"; do
    if [[ -d "$dir" ]]; then
        TARGETS+=("./$dir")
    else
        echo "跳过不存在的目录：$dir/"
    fi
done

for file in ./*.md; do
    [[ -f "$file" ]] && TARGETS+=("$file")
done

if [[ ${#TARGETS[@]} -eq 0 ]]; then
    echo "错误：没有需要打包的内容。"
    exit 1
fi

mapfile -d '' -t FILES < <(find "${TARGETS[@]}" -print0)
wait "$!"

TOTAL=${#FILES[@]}

# ZIP 的 -@ 参数不支持包含换行符的文件名
for file in "${FILES[@]}"; do
    if [[ "$file" == *$'\n'* ]]; then
        echo "错误：存在包含换行符的文件名。"
        exit 1
    fi
done

# 临时目录，避免打包失败后留下不完整的压缩包
TMP_DIR=$(mktemp -d "$OUT_DIR/.backup.XXXXXX")
trap 'rm -rf -- "$TMP_DIR"' EXIT

# ==================== 开始压缩 ====================

echo
echo "待打包条目：$TOTAL"
echo "输出文件：$ZIP_FILE"
echo

printf '%s\n' "${FILES[@]}" |
    LC_ALL=C stdbuf -oL zip -y -nw -MM \
        "$TMP_DIR/$FILENAME" -@ |
    awk -v total="$TOTAL" '
    BEGIN {
        count = 0
        width = 40
        start = systime()
    }

    /^[[:space:]]*adding:/ {
        count++
        percent = count * 100 / total
        filled = int(width * count / total)

        elapsed = systime() - start
        eta = int(elapsed * (total - count) / count)

        bar = ""
        for (i = 0; i < width; i++) {
            bar = bar (i < filled ? "█" : "░")
        }

        printf "\r[%s] %6.2f%%  %d/%d  ETA %02d:%02d:%02d",
            bar, percent, count, total,
            int(eta / 3600),
            int(eta % 3600 / 60),
            eta % 60

        fflush()
    }

    END {
        printf "\n"
    }'

# ==================== 完成 ====================

mv -- "$TMP_DIR/$FILENAME" "$ZIP_FILE"

echo
echo "打包完成！"
echo "文件路径：$ZIP_FILE"
echo "文件大小：$(du -h "$ZIP_FILE" | cut -f1)"