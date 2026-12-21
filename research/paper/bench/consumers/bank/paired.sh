#!/usr/bin/env bash
# Stock binaries are prev/frontend and prev/probe. Experimental binaries are
# front0, front36, probe0 and probe36, all local to the results directory.
set -euo pipefail
for lock in prindal-rs8-campaign prindal-addition-encoder-benchmark bare-spin-benchmark hypercat-benchmark hypercat-global-benchmark;do
 exec {fd}>"/tmp/$lock.lock"
 flock -n "$fd"
done
export RAYON_NUM_THREADS=1 FLOCK_VERIFY_THREADS=1 FLOCK_ALLCORE=0

for cpu in 7 15;do test "$(cat /sys/devices/system/cpu/cpu$cpu/cpufreq/scaling_max_freq)" = 4500000;done
test "$(cat /sys/devices/system/cpu/cpufreq/boost)" = 0
mkdir final
: >noise
(while true;do top -bn2 -d1 -w 240 | awk '/^top -/{f++} f==2 && $1 ~ /^[0-9]+$/ && $9+0>25 && $12 !~ /^(front|probe|top|kworker)/ {print $12, $9}' >>noise; done) &
monitor=$!
trap 'kill "$monitor" 2>/dev/null || true' EXIT
for p in 1 2 3;do
 case $p in
 1) order="old 0 36";;
 2) order="0 36 old";;
 3) order="36 old 0";;
 esac
 for mode in release same split solo;do
 for m in $order reg;do
 if test $m = reg && test "$mode" = release;then continue;fi
 extra=
 base=./
 suffix=$m
 if [[ $m = old || $m = reg ]];then base=prev/;suffix=;fi
 if test $m = reg;then extra=-regular;fi
 bin=${base}probe${suffix}
 case $mode in
 release) bin=./front$m; if test "$m" = old;then bin=prev/frontend;fi;opt='-spinOtBench -paired';;
 same) opt='-paired -rx 15';;
 split) opt='-paired -rx 7';;
 solo) opt='';;
 esac
 f=final/$mode-$m-$p.jsonl
 taskset -c 15 "$bin" $opt -nt -logN 20 -trials 101 $extra >"$f" 2>&1
 grep -q '"initial_hashed_ots_verified":true' "$f"
 if test "$mode" != solo;then grep -q '"all_batches_verified":true' "$f";fi
 done
 echo pass=$p $mode $(date -u)
 done
done
kill "$monitor" 2>/dev/null||true
wait "$monitor"||true
trap - EXIT
test ! -s noise
echo VERIFIED
