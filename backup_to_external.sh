#!/usr/bin/env bash
# backup_to_external.sh — 伴生库+四书 v2 外部盘首次备份（一键）
# 用法: ./backup_to_external.sh [外部盘挂载点]   (缺省自动发现最新挂载的外置盘)
set -e

STAMP=$(date +%Y%m%d_%H%M)
SRC_GIT="/Users/jiaogenlin/Projects/generation-clearance-dynamics.git"
SRC_WORK="/Users/jiaogenlin/Projects/generation-clearance-dynamics"
SRC_BOOKS="/Users/jiaogenlin/Projects/ai-half/docs"

# 自动发现外置盘（排除系统盘）
if [ -z "$1" ]; then
  DEST=""
  for v in /Volumes/*; do
    [ "$v" = "/Volumes/Macintosh HD" ] && continue
    if [ -d "$v" ] && [ -w "$v" ]; then DEST="$v"; break; fi
  done
  [ -z "$DEST" ] && { echo "✗ 未发现外置盘——请插入外置盘后重试, 或指定挂载点: $0 /Volumes/<盘名>"; exit 1; }
else
  DEST="$1"
  [ -d "$DEST" ] || { echo "✗ 挂载点不存在: $DEST"; exit 1; }
fi

DEST="$DEST/gcd_backup_$STAMP"
mkdir -p "$DEST"
echo "═══ 伴生库外部备份 → $DEST ═══"

# 1) bare 镜像（完整历史）
echo "[1/3] bare 镜像打包…"
tar -czf "$DEST/generation-clearance-dynamics.git.tar.gz" -C "$(dirname $SRC_GIT)" "$(basename $SRC_GIT)"
echo "    $(du -h "$DEST"/generation-clearance-dynamics.git.tar.gz | cut -f1)"

# 2) 工作库快照（含 BACKUP.md 手册）
echo "[2/3] 工作库快照…"
tar -czf "$DEST/generation-clearance-dynamics_work.tar.gz" -C "$(dirname $SRC_WORK)" "$(basename $SRC_WORK)"
echo "    $(du -h "$DEST"/generation-clearance-dynamics_work.tar.gz | cut -f1)"

# 3) 四书 v2 发布包（MD+EPUB）
echo "[3/3] 四书 v2 发布包…"
mkdir -p "$DEST/four_books_v2"
cp "$SRC_BOOKS/book/生成-清除动力学_v1.2_判据4系列增补.md" \
   "$SRC_BOOKS/book/生成-清除动力学_v1.2_判据4系列增补.epub" \
   "$SRC_BOOKS/book_environment/AI时代的生存环境_v2.0_治理与判据4增补.md" \
   "$SRC_BOOKS/book_environment/AI时代的生存环境_v2.0_治理与判据4增补.epub" \
   "$SRC_BOOKS/book_aging/衰老的生成清除动力学_v0.2_环论视角增补.md" \
   "$SRC_BOOKS/book_aging/衰老的生成清除动力学_v0.2_环论视角增补.epub" \
   "$SRC_BOOKS/book_cancer/泛癌的代谢免疫动力学_v0.2_环论判据增补.md" \
   "$SRC_BOOKS/book_cancer/泛癌的代谢免疫动力学_v0.2_环论判据增补.epub" \
   "$DEST/four_books_v2/"
echo "    $(du -sh "$DEST/four_books_v2" | cut -f1)"

# 校验清单
echo "═══ 备份完成 ═══"
ls -lhR "$DEST" | tail -15
echo "校验: tar -tzf <包> | wc -l 应与源文件数一致"
echo "加密可选: gpg -c <tar.gz> 后删除明文包"
