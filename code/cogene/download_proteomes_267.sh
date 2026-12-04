#!/usr/bin/env bash
# 267 物种蛋白组下载（Ensembl Plants release-116）——幂等断点续跑
# 用法: bash download_proteomes_267.sh [--workers 8]
# 产物: scene_mathematics/extended/computational_botany/proteome_cache_267/{name}.pep.all.fa.gz
# 日志: 同目录 download_267.log（每物种一行: name<TAB>status<TAB>size）
set -u
BASE="https://ftp.ensemblgenomes.org/pub/plants/release-116/fasta"
OUT="$(cd "$(dirname "$0")" && pwd)/proteome_cache_267"
SPECIES_JSON="$(cd "$(dirname "$0")" && pwd)/stomata_loop/data/ensembl_plants_species.json"
LOG="$OUT/download_267.log"
mkdir -p "$OUT"
W=${2:-8}

python3 - "$SPECIES_JSON" > "$OUT/_names.txt" << 'PY'
import json, sys
d = json.load(open(sys.argv[1]))
for s in d['species']:
    print(s['name'])
PY

echo "species: $(wc -l < "$OUT/_names.txt")  workers: $W" | tee -a "$LOG"

dl_one() {
    local name="$1"
    local gz="$OUT/$name.pep.all.fa.gz"
    # 幂等：已有且 >100KB 视为完成
    if [ -f "$gz" ] && [ "$(stat -f%z "$gz" 2>/dev/null || echo 0)" -gt 100000 ]; then
        echo -e "$name\tSKIP\t$(stat -f%z "$gz")" >> "$LOG"
        return 0
    fi
    # 列目录取真文件名（连接极不稳定——重试循环 直连/代理交替）
    local fname=""
    for i in 1 2 3 4 5; do
        if [ $((i % 2)) -eq 1 ]; then
            fname=$(curl --noproxy '*' -4 -s --max-time 40 "http://ftp.ensemblgenomes.org/pub/plants/release-60/fasta/$name/pep/" | grep -o "${name}\\.[^\"]*\\.pep\\.all\\.fa\\.gz" | head -1)
        else
            fname=$(curl --noproxy '*' -4 -s --max-time 40 -x http://127.0.0.1:7890 "http://ftp.ensemblgenomes.org/pub/plants/release-60/fasta/$name/pep/" | grep -o "${name}\\.[^\"]*\\.pep\\.all\\.fa\\.gz" | head -1)
        fi
        [ -n "$fname" ] && break
    done
    [ -z "$fname" ] && fname="${name}.pep.all.fa.gz"
    # 下载：直连/代理交替 5 次
    local ok=0
    for i in 1 2 3 4 5; do
        local url="http://ftp.ensemblgenomes.org/pub/plants/release-60/fasta/$name/pep/$fname"
        if [ $((i % 2)) -eq 0 ]; then
            curl --noproxy '*' -4 -s --max-time 900 -x http://127.0.0.1:7890 -o "$gz.part" "$url" && ok=1 || ok=0
        else
            curl --noproxy '*' -4 -s --max-time 900 -o "$gz.part" "$url" && ok=1 || ok=0
        fi
        local sz2=$(stat -f%z "$gz.part" 2>/dev/null || echo 0)
        local magic=$(head -c 2 "$gz.part" 2>/dev/null | xxd -p 2>/dev/null)
        if [ "$ok" = "1" ] && [ "$sz2" -gt 100000 ] && [ "$magic" = "1f8b" ]; then
            mv "$gz.part" "$gz"
            echo -e "$name\tOK\t$sz2" >> "$LOG"
            return 0
        fi
        rm -f "$gz.part"
    done
    echo -e "$name\tFAIL\t0" >> "$LOG"
}
export -f dl_one
export OUT LOG

xargs -P "$W" -I{} bash -c 'dl_one "$@"' _ {} < "$OUT/_names.txt"
ok=$(grep -c 'OK' "$LOG" 2>/dev/null || echo 0)
skip=$(grep -c 'SKIP' "$LOG" 2>/dev/null || echo 0)
bad=$(grep -c 'FAIL\|BAD' "$LOG" 2>/dev/null || echo 0)
echo "DONE ok=$ok skip=$skip bad=$bad" | tee -a "$LOG"
