#!/bin/bash
set -euo pipefail
. ../locks
test "$(cat /sys/devices/system/cpu/cpufreq/boost)" = 0
ulimit -c 0
tag=$1
mkdir "$tag"
bench_case() {
    local k=$1 rtt=$2 t=$3 c=$4 spec=$5 p=$6 n=$7 bin=./bench tx rx cache file
    local opt=() htx hrx
    local label=$spec
    if [[ $spec == p* && $spec != prior ]];then spec=h${spec#p};fi
    if [[ $spec == h* ]];then
        IFS=_ read -r htx hrx tx rx cache <<<"${spec#h}"
        opt+=(-txOuter "$htx" -rxOuter "$hrx" -txLead "${tx:-0}" -rxLead "${rx:-0}")
        if [[ $cache == c ]];then opt+=(-cacheLead);fi
        bin=./outerbench
        if [[ $label == p* ]];then bin=./pfbench;fi
    else
    IFS=_ read -r tx rx cache <<<"$spec"
    if [[ $spec == prior ]];then
        bin=../network/bench
    else
        opt+=(-txLead "$tx" -rxLead "$rx")
        if [[ $cache == c ]];then opt+=(-cacheLead);fi
    fi
    fi
    if [[ $tag == audit || $tag == hashcheck || $tag == pfcheck ]];then opt+=(-audit);fi
    file=$tag/$k-$rtt-$t-$c-$label-$p.log
    timeout 30 taskset -c 15 "$bin" -paired -wall -nt -rx 7 -k "$k" -trials "$n" -rtt "$rtt" -tile "$t" -chunk "$c" -buffered "${opt[@]}" >"$file" 2>&1
    grep -q '^verified' "$file"
    test "$(grep -c '^wall ' "$file")" = "$n"
    if [[ $tag == audit || $tag == hashcheck || $tag == pfcheck ]];then
        grep '^audit ' "$file" | cmp - "../epoch/checks/$k-ref.txt"
    fi
}
case $tag in
audit)
    for k in 1048576 1048704 524288 2097152;do
        for spec in 0_0 24_113 72_144_c 24_999 999_999;do
            bench_case "$k" 1000 16 24 "$spec" 1 3
        done
        bench_case "$k" 1000 17 77 77_103 1 3
        echo matched "$k"
    done;;
pilot)
    for rtt in 1000 10000;do
        for spec in prior 0_0 24_0_c 24_0 96_0 0_96 0_999 24_48_c 24_96 24_192 24_999 24_999_c 96_999 999_999;do
            bench_case 1048576 "$rtt" 16 24 "$spec" 1 17
            echo "$rtt $spec $(date -u)"
        done
    done;;
extra)
    test "$(cat test.exit)" = 0
    for rtt in 10000 1000;do
        for spec in prior 999_0 999_0_c 999_48 999_144 192_0 96_0 0_0;do
            for c in 24 48;do
                bench_case 1048576 "$rtt" 16 $c "$spec" 1 17
            done
            echo "$rtt $spec $(date -u)"
        done
    done;;
hashcheck)
    for k in 1048576 1048704 524288 2097152;do
        for spec in h2048_2048 h8192_16384 h65536_65536_24_113_c;do
            bench_case "$k" 1000 16 24 "$spec" 1 3
        done
        echo matched "$k"
    done;;
hashgrid)
    for rtt in 1000 10000;do
        for spec in prior h0_0 h512_512 h2048_2048 h8192_8192 h16384_16384 h65536_65536 h0_8192 h8192_0 h8192_8192_24_0_c h8192_8192_999_0;do
            bench_case 1048576 "$rtt" 16 24 "$spec" 1 21
            echo "$rtt $spec $(date -u)"
        done
    done;;
pfcheck)
    for k in 1048576 1048704 524288 2097152;do
        for spec in p4096_4096 p16384_16384 p65536_65536;do
            bench_case "$k" 1000 16 24 "$spec" 1 3
        done
        echo matched "$k"
    done;;
pfgrid)
    for rtt in 1000 10000;do
        for spec in prior p2048_2048 p4096_4096 p8192_8192 p16384_16384 p32768_32768 p65536_65536 p0_16384 p16384_0 p16384_16384_24_0_c p16384_16384_999_0;do
            bench_case 1048576 "$rtt" 16 24 "$spec" 1 21
            echo "$rtt $spec $(date -u)"
        done
    done;;
confirm)
    test "$(cat pfjob.exit)" = 0
    cases=(prior p16384_16384 p16384_16384_24_0_c p65536_65536)
    for p in 1 2 3 4;do
        for k in 1048576 524288 1048704 2097152;do
            rates="1000";n=21
            if test "$k" = 1048576;then rates="0 1000 10000 40000";n=31;fi
            for rtt in $rates;do
                for j in 0 1 2 3;do
                    bench_case "$k" "$rtt" 16 24 "${cases[$(((j+p)%4))]}" "$p" "$n"
                done
                echo "$p $k $rtt $(date -u)"
            done
        done
    done;;
*) exit 2;;
esac
