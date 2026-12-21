#!/bin/bash
set -euo pipefail
. ../locks
test "$(cat /sys/devices/system/cpu/cpufreq/boost)" = 0
ulimit -c 0
mkdir "$1"
bench_case() {
    local k=$1 rtt=$2 tile=$3 chunk=$4 mode=$5 pass=$6 n=$7 file
    local opt=()
    if [[ $mode != old ]];then opt=(-tile "$tile" -chunk "$chunk");fi
    if [[ $mode == buf ]];then opt+=(-buffered);fi
    if [[ $tag == audit || $tag == crosscheck ]];then opt+=(-audit);fi
    file=$tag/$k-$rtt-$tile-$chunk-$mode-$pass.log
    timeout 30 taskset -c 15 ./bench -paired -wall -nt -rx 7 -k "$k" -trials "$n" -rtt "$rtt" "${opt[@]}" >"$file" 2>&1
    grep -q '^verified' "$file"
    test "$(grep -c '^wall ' "$file")" = "$n"
    if [[ $tag == audit || $tag == crosscheck ]];then
        grep '^audit ' "$file" | cmp - "../epoch/checks/$k-ref.txt"
    fi
}
tag=$1
case $tag in
audit)
    for k in 1048576 1048704 524288 2097152;do
        for mode in await buf;do
            bench_case "$k" 1000 24 8 "$mode" 1 3
            bench_case "$k" 10000 17 77 "$mode" 1 3
            bench_case "$k" 0 24 24 "$mode" 1 3
        done
        echo matched "$k"
    done;;
crosscheck)
    test "$(cat confirmjob.exit)" = 0
    for k in 1048576 1048704 524288 2097152;do
        for mode in await buf;do
            bench_case "$k" 1000 16 24 "$mode" 1 3
            bench_case "$k" 40000 16 48 "$mode" 1 3
        done
        echo checked "$k"
    done;;
grid)
    for p in 1 2;do
        modes="await buf";tiles="8 16 24";chunks="8 24 48 96"
        if [[ $p == 2 ]];then modes="buf await";tiles="24 16 8";chunks="96 48 24 8";fi
        for rtt in 1000 20000;do
            for t in $tiles;do
                for c in $chunks;do
                    for m in $modes;do bench_case 1048576 "$rtt" "$t" "$c" "$m" "$p" 15;done
                done
                echo "$p $rtt $t $(date -u)"
            done
        done
    done;;
confirm)
    test "$(cat sweep.exit)" = 0
    cases=("0 0 old" "16 24 await" "16 24 buf" "16 48 await" "16 48 buf")
    for p in 1 2 3 4 5;do
        for rtt in 0 1000 10000 40000 80000;do
            for j in 0 1 2 3 4;do
                read -r tile chunk mode <<<"${cases[$(((j+2*p)%5))]}"
                bench_case 1048576 "$rtt" "$tile" "$chunk" "$mode" "$p" 21
            done
            echo "$p $rtt $(date -u)"
        done
    done;;
*) exit 2;;
esac
