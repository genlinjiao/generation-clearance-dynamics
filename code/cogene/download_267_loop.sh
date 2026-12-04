#!/usr/bin/env bash
# 持久轮询：网络窗口开启时幂等批量完成，OK+SKIP=267 即停
LOG="$(cd "$(dirname "$0")" && pwd)/proteome_cache_267/download_267.log"
while true; do
    bash "$(cd "$(dirname "$0")" && pwd)/download_proteomes_267.sh" --workers 8 >> /tmp/dl267loop.log 2>&1
    ok=$(grep -c '	OK	' "$LOG" 2>/dev/null || echo 0)
    skip=$(grep -c '	SKIP	' "$LOG" 2>/dev/null || echo 0)
    echo "$(date '+%m-%d %H:%M') loop: ok=$ok skip=$skip" >> "$LOG"
    [ $((ok + skip)) -ge 267 ] && { echo "$(date '+%m-%d %H:%M') ALL DONE" >> "$LOG"; break; }
    sleep 1800
done
