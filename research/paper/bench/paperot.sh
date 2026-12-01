#!/bin/bash
# Paper Silent OT campaign on libOTe master (Turbo SPIN 0.4.3).
# Three serial processes per configuration, 101 batches after 5 warmups each.
set -u
exec 9>/tmp/prindal-rs8-campaign.lock; flock -x 9
C=~/turbo/cmp/paperot2; mkdir -p $C; OUT=$C/summary.txt; RAW=$C/raw.jsonl; : > $OUT; : > $RAW
log() { echo "$@" >> $OUT; }
W=~/turbo/libote_pr_full; B=$W/out/build/linux
cd $W && git fetch -q origin && git checkout -q -f --detach 1acd63e345d638aaebfabff0885dc269c8733873 && git clean -qfd -e out || { log CHECKOUT_FAIL; exit 1; }
log "libOTe $(git rev-parse HEAD)"
cmake --build $B --target frontend_libOTe --parallel 8 > $C/build.log 2>&1 || { log BUILD_FAIL; grep -B2 -A6 error $C/build.log | head -30 >> $OUT; exit 1; }
FE=$C/frontend_libOTe; cp $B/frontend/frontend_libOTe $FE
sed -i 's|auto wire=sendSocket.getOutbound();require(bool(wire));|auto wire=sendSocket.getOutbound();require(bool(wire));if(round==5)std::cout<<"{\\"wire_bytes\\":"<<wire->size()<<"}\\n";|' frontend/SpinOtBench.cpp
grep -q wire_bytes frontend/SpinOtBench.cpp || { log PATCH_FAIL; exit 1; }
cmake --build $B --target frontend_libOTe --parallel 8 >> $C/build.log 2>&1 || { log WIRE_BUILD_FAIL; exit 1; }
cp $B/frontend/frontend_libOTe $C/frontend_wire; git checkout -q -f -- frontend/SpinOtBench.cpp
log "frontend sha256 $(sha256sum $FE | cut -d' ' -f1)"
log "compiler $(/usr/bin/c++ --version | head -1)"
log "spin_tag $(grep -o 'GIT_TAG \"[0-9a-f]*' $W/thirdparty/getSpin.cmake)"
log "cache $(grep -E '^ENABLE_(VAES|AVX512):' $B/CMakeCache.txt | tr '\n' ' ')"
log "boost $(cat /sys/devices/system/cpu/cpufreq/boost) max_khz $(cat /sys/devices/system/cpu/cpu15/cpufreq/scaling_max_freq) gov $(cat /sys/devices/system/cpu/cpu15/cpufreq/scaling_governor)"
LK="flock /tmp/prindal-addition-encoder-benchmark.lock flock /tmp/bare-spin-benchmark.lock flock /tmp/hypercat-benchmark.lock flock /tmp/hypercat-global-benchmark.lock taskset -c 15"
waitidle() { while pgrep -x lean >/dev/null || pgrep -x lake >/dev/null || pgrep -x cc1plus >/dev/null || pgrep -x ninja >/dev/null || pgrep -x make >/dev/null || pgrep -x cargo >/dev/null || pgrep -x rustc >/dev/null || pgrep -f pbuild.py >/dev/null; do sleep 30; done; }
waitidle
cd $C
for mode in -regular ""; do for n in 18 20; do
  log "== check logN $n mode '$mode'"; $LK $FE -spinOtBench -logN $n $mode -check 2>&1 | grep -iE "digest|fail|error" >> $OUT
done; done
run() { # label, args...
  local label=$1; shift
  for p in 1 2 3; do
    $LK $FE -spinOtBench -trials 101 "$@" 2>&1 | grep '"party"' | sed "s/^/{\"label\":\"$label\",\"proc\":$p,\"row\":/; s/\$/}/" >> $RAW
  done
  log "done $label"
}
for n in 18 20; do
  run reg_nt_$n -logN $n -regular -nt
  run reg_cached_$n -logN $n -regular
  run reg_nt_consume_$n -logN $n -regular -nt -consume
  run reg_cached_consume_$n -logN $n -regular -consume
  run reg_nt_paired_$n -logN $n -regular -nt -paired
  run sta_nt_$n -logN $n -nt
  run sta_cached_$n -logN $n
  run sta_nt_consume_$n -logN $n -nt -consume
  run sta_cached_consume_$n -logN $n -consume
  run sta_nt_paired_$n -logN $n -nt -paired
done
for n in 13 14 15 16 17; do
  run reg_nt_$n -logN $n -regular -nt
  run sta_nt_$n -logN $n -nt
done
for n in 13 14 15 16 17 18 20; do for mode in -regular ""; do
  log "wire logN $n '$mode' $($C/frontend_wire -spinOtBench -trials 1 -logN $n $mode -nt 2>&1 | grep -E 'wire_bytes|geometry' | paste -sd' ')"
done; done
log PAPEROT_DONE
