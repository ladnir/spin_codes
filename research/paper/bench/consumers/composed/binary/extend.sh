#!/bin/bash
set -euo pipefail
. ../locks
test "$(cat /sys/devices/system/cpu/cpufreq/boost)" = 0
ulimit -c 0
mkdir extended
for p in 0 1 2 3;do
    for cell in 524288:1000:97 1048576:10000:161;do
        IFS=: read -r k rtt n <<<"$cell"
        for j in 0 1;do
            m=$((2*((p+j)%2)))
            f=extended/$k-$m-1-$n-$rtt-0-$p.log
            noise=stationary
            if [[ $m == 0 ]];then noise=regular;fi
            timeout 45 taskset -c 15 ./bench "$k" "$noise" 1 "$n" "$rtt" 0 >"$f" 2>&1
            grep -q '^verified' "$f"
            test "$(grep -c '^batch ' "$f")" = "$n"
        done
        echo "$p $cell $(date -u)"
    done
done
