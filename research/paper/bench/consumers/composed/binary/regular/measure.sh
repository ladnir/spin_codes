#!/bin/bash
set -euo pipefail
ulimit -c 0
. ../locks
test "$(cat /sys/devices/system/cpu/cpufreq/boost)" = 0
unset BINARY_TEST_FALLBACK_CPU
mkdir audit confirm
run() {
    local k=$1 m=$2 t=$3 n=$4 rtt=$5 uneven=$6 p=$7 dir=$8
    local f=$dir/$k-$m-$t-$n-$rtt-$uneven-$p.log
    local exe=./bench-cpp noise=regular
    case $m in
        prior) exe=../binaryauto/bench;;
        asm) exe=./bench-asm;;
        cpp) ;;
        stationary) noise=stationary;;
        fallback) exe=./bench-control;;
        *) exit 1;;
    esac
    timeout 35 taskset -c 15 "$exe" "$k" "$noise" "$t" "$n" "$rtt" "$uneven" >"$f" 2>&1
    grep -q '^verified' "$f"
    test "$(grep -c '^batch ' "$f")" = "$n"
}
for exe in bench-cpp bench-asm; do
    timeout 60 taskset -c 15 ./$exe >audit/$exe.txt
    timeout 60 taskset -c 15 ./$exe reference >>audit/$exe.txt
    test "$(grep -c '^matched ' audit/$exe.txt)" = 6
done
for t in 0 1;do
    for cpu in 7 15;do
        BINARY_TEST_FALLBACK_CPU=$cpu run 1048832 fallback "$t" 4 0 1 "$cpu" audit
    done
    for k in 262144 524288 1048832 2097152 2097408;do
        for exe in asm cpp;do run "$k" "$exe" "$t" 4 0 1 0 audit; done
    done
done
echo "checked $(date -u)"
cases=(prior cpp asm stationary)
for p in 0 1 2 3;do
    for cell in 1048576:0:1 1048576:1000:1 1048576:10000:1 524288:1000:1 786432:1000:1 1048832:1000:1 1310720:1000:1 2097152:1000:1 1048576:1000:0;do
        IFS=: read -r k rtt t <<<"$cell"
        for j in 0 1 2 3;do
            run "$k" "${cases[$(((j+p)%4))]}" "$t" 22 "$rtt" 0 "$p" confirm
        done
        echo "$p $cell $(date -u)"
    done
done
