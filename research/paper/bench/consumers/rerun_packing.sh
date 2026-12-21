#!/usr/bin/env bash
# Run in an empty directory with old and new production frontends as arguments.
# Optional arguments 3 and 4 are the corresponding paired_probe executables.
set -euo pipefail
requests=(8192 65536 262144 1048576 1048704)
release_sizes=(18 20)
solo=0
if [[ ${1:-} == --stationary ]]; then
    shift
    solo=1
    requests=(8192 65536 262144 1048575 1048576 1048577 1048591 1048704 2097152)
    release_sizes+=(21)
fi
if (( $# != 2 && $# != 4 )); then
    echo "usage: $0 [--stationary] old new [old-probe new-probe]" >&2
    exit 2
fi
for exe in "$@"; do test -x "$exe"; done
for lock in prindal-rs8-campaign prindal-addition-encoder-benchmark bare-spin-benchmark hypercat-benchmark hypercat-global-benchmark; do
    exec {fd}>"/tmp/$lock.lock"
    flock -n "$fd"
done
test "$(cat /sys/devices/system/cpu/cpufreq/boost)" = 0
for cpu in 7 15; do
    test "$(cat /sys/devices/system/cpu/cpu$cpu/cpufreq/scaling_max_freq)" = 4500000
done
mkdir checks samples
taskset -c 15 "$2" -u 195 196 197 198 199 201 202 203 220 221 222 223 224 228 229 233 >checks/test.log 2>&1
grep -a 'All Passed (16)' checks/test.log
for tag in reg sta; do
    flags=()
    if [[ $tag == reg ]]; then flags=(-regular); fi
    for k in "${requests[@]}"; do
        for name in old new; do
            bin=$1
            if [[ $name == new ]]; then bin=$2; fi
            taskset -c 15 "$bin" -spinOtBench -k "$k" -check "${flags[@]}" >"checks/$tag-$k-$name.check" 2>&1
            grep -q 'correctness: passed, output digest' "checks/$tag-$k-$name.check"
        done
        cmp "checks/$tag-$k-old.check" "checks/$tag-$k-new.check"
    done
done
modes=(release)
if (( $# == 4 )); then modes+=(same split); fi
for p in 1 2 3; do
    order=(old new)
    if (( p == 2 )); then order=(new old); fi
    for mode in "${modes[@]}"; do
        sizes=(20)
        if [[ $mode == release ]]; then sizes=("${release_sizes[@]}"); fi
        for n in "${sizes[@]}"; do
            for tag in reg sta; do
                for name in "${order[@]}"; do
                    if [[ $mode == release ]]; then
                        bin=$1
                        if [[ $name == new ]]; then bin=$2; fi
                        args=(-spinOtBench)
                    else
                        bin=$3
                        if [[ $name == new ]]; then bin=$4; fi
                        args=(-rx 15)
                        if [[ $mode == split ]]; then args=(-rx 7); fi
                    fi
                    if [[ $tag == reg ]]; then args+=(-regular); fi
                    f="samples/$tag-$n-$mode-$name-$p.jsonl"
                    taskset -c 15 "$bin" "${args[@]}" -nt -logN "$n" -trials 101 -paired >"$f" 2>&1
                    grep -q '"initial_hashed_ots_verified":true' "$f"
                    grep -q '"all_batches_verified":true' "$f"
                done
            done
        done
    done
done
if (( solo && $# == 4 )); then
    mkdir solo
    for p in 1 2 3; do
        order=(old new)
        if (( p == 2 )); then order=(new old); fi
        for tag in reg sta; do
            args=()
            if [[ $tag == reg ]]; then args=(-regular); fi
            for name in "${order[@]}"; do
                bin=$3
                if [[ $name == new ]]; then bin=$4; fi
                f="solo/$tag-$name-$p.jsonl"
                taskset -c 15 "$bin" -nt -logN 20 -trials 101 "${args[@]}" >"$f" 2>&1
                grep -q '"initial_hashed_ots_verified":true' "$f"
            done
        done
    done
fi
