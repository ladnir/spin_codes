#!/bin/bash
set -euo pipefail
ulimit -c 0
. ../locks
test "$(cat /sys/devices/system/cpu/cpufreq/boost)" = 0
unset BINARY_TEST_FALLBACK_CPU
mkdir audit confirm mixed
timeout 30 taskset -c 15 ./bench >audit/legacy.txt
grep -q '^legacy reference matched' audit/legacy.txt
test_case() {
    local k=$1 m=$2 t=$3 n=$4 rtt=$5 uneven=$6 p=$7 dir=$8
    local f=$dir/$k-$m-$t-$n-$rtt-$uneven-$p.log
    local exe=./bench noise=stationary
    if [[ $m == 0 ]]; then noise=regular; fi
    if [[ $m == 1 ]]; then exe=./control; fi
    timeout 40 taskset -c 15 "$exe" "$k" "$noise" "$t" "$n" "$rtt" "$uneven" >"$f" 2>&1
    grep -q '^verified' "$f"
    test "$(grep -c '^batch ' "$f")" = "$n"
}
for k in 524288 1048832 2097152;do
    for m in 0 1 2;do
        for t in 0 1;do test_case "$k" "$m" "$t" 4 0 1 0 audit;done
    done
done
# Each peer alone can veto the tiled layout. Both must fall back.
for cpu in 7 15; do
    for t in 0 1; do
        BINARY_TEST_FALLBACK_CPU=$cpu test_case 1048832 1 "$t" 4 0 1 "$cpu" mixed
    done
done
for k in 262144 2097408;do
    for t in 0 1;do test_case "$k" 2 "$t" 4 0 1 0 mixed;done
done
echo "checked $(date -u)"
for p in 0 1 2 3 4 5;do
    for cell in 1048576:0:1:65 1048576:1000:1:65 1048576:10000:1:21 524288:1000:1:33 2097152:1000:1:33 1048576:1000:0:33;do
        IFS=: read -r k rtt t n <<<"$cell"
        for j in 0 1 2;do
            m=$(( (p + (1-2*(p/3))*j + 6) % 3 ))
            test_case "$k" "$m" "$t" "$n" "$rtt" 0 "$p" confirm
        done
        echo "$p $cell $(date -u)"
    done
done
