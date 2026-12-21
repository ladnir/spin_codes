#!/bin/bash
set -euo pipefail
. ../locks
test "$(cat /sys/devices/system/cpu/cpufreq/boost)" = 0
ulimit -c 0
tag=$1
mkdir "$tag"
bench_case() {
    local k=$1 rtt=$2 mode=$3 tile=$4 rx=$5 msg=$6 out=$7 p=$8 n=$9
    local bin=./pair-asm f
    local opt=(-tile "$tile" -chunk "$msg" -buffered)
    case $mode in
        prior) bin=../network/bench;;
        prototype) bin=../leadtest/pfbench;opt+=(-txOuter "$out" -rxOuter "$out");;
        asm|cpp) bin=./pair-$mode;opt+=(-rxTile "$rx" -output "$out");;
        *) exit 1;;
    esac
    if [[ $tag == audit ]];then opt+=(-audit);fi
    f=$tag/$k-$rtt-$mode-$tile-$rx-$msg-$out-$p.log
    timeout 35 taskset -c 15 "$bin" -paired -wall -nt -rx 7 -k "$k" -trials "$n" -rtt "$rtt" "${opt[@]}" >"$f" 2>&1
    grep -q '^verified' "$f"
    test "$(grep -c '^wall ' "$f")" = "$n"
    if [[ $tag == audit ]];then
        grep '^audit ' "$f" | cmp - "../epoch/checks/$k-ref.txt"
    fi
}
case $tag in
audit)
    for k in 1048576 1048704 524288 524416 786432 1310720 2097152;do
        for mode in asm cpp;do
            bench_case "$k" 1000 "$mode" 16 16 24 16384 1 3
            bench_case "$k" 1000 "$mode" 17 13 77 3968 1 3
            bench_case "$k" 0 "$mode" 24 8 8 65536 1 3
        done
        echo matched "$k"
    done;;
confirm)
    cases=(prior prototype asm cpp)
    for p in 1 2 3 4;do
        for k in 1048576 524288 1048704 2097152;do
            rates="1000";n=21;out=16384
            if test "$k" = 1048576;then rates="0 1000 10000 40000";n=31;fi
            if test "$k" = 2097152;then out=65536;fi
            for rtt in $rates;do
                for j in 0 1 2 3;do
                    bench_case "$k" "$rtt" "${cases[$(((j+p)%4))]}" 16 16 24 "$out" "$p" "$n"
                done
                echo "$p $k $rtt $(date -u)"
            done
        done
    done;;
*) exit 2;;
esac
