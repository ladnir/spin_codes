#!/bin/bash
set -euo pipefail
. ../locks
test "$(cat /sys/devices/system/cpu/cpufreq/boost)" = 0
ulimit -c 0
mkdir audit stages confirm
for mode in probe fuse packed packed-probe;do
    timeout 40 taskset -c 15 "$mode/bench" reference >audit/$mode.txt 2>&1
    n=6
    if [[ $mode == packed* ]];then n=13;fi
    test "$(grep -c '^matched' audit/$mode.txt)" = "$n"
done
run() {
    local d=$1 k=$2 m=$3 t=$4 n=$5 rtt=$6 i=$7
    local exe=$m/bench f=$d/$k-$t-$rtt-$i-$m.log
    if [[ $m == base ]];then exe=../regularstream/bench-cpp;fi
    timeout 35 taskset -c 15 "$exe" "$k" regular "$t" "$n" "$rtt" 0 >"$f" 2>&1
    grep -q '^verified' "$f"
    test "$(grep -c '^batch ' "$f")" = "$n"
}
echo "validated $(date -u)"
for pass in 0 1 2;do
    for k in 1048320 1048576 1048832 1049088 1310720;do
        modes=(probe packed-probe)
        for j in 0 1;do
            run stages "$k" "${modes[$(((pass+j)%2))]}" 1 19 1000 "$pass"
        done
    done
    echo "phases $pass $(date -u)"
done
modes=(base fuse packed)
for pass in 0 1 2 3 4 5;do
    for c in 1048320:1:1000 1048576:1:1000 1048832:1:1000 1049088:1:1000 1048832:1:0 1048832:0:1000 1310720:1:1000 524544:1:1000 786432:1:1000 1835008:1:1000 2097152:1:1000;do
        IFS=: read -r k t rtt <<<"$c"
        for j in 0 1 2;do
            run confirm "$k" "${modes[$(((pass+(1-2*(pass/3))*j+6)%3))]}" "$t" 19 "$rtt" "$pass"
        done
    done
    echo "performance $pass $(date -u)"
done
