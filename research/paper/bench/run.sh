#!/bin/bash
# Turbo transpose campaign at SPIN 0.4.3, same protocol as campaign.sh:
# K = 2^14..2^26, seeds 113 211 2027 7919, two passes in opposite seed order.
set -u
exec 9>/tmp/prindal-rs8-campaign.lock; flock -x 9
D=~/turbo/spin043bench; OUT=$D/summary_inplace.txt; CSV=$D/campaign_inplace.csv; : > $OUT
log() { echo "$@" >> $OUT; }
rm -rf $D/spin $D/build && mkdir -p $D && cd $D || exit 1
curl -sL https://github.com/ladnir/spin_codes/archive/43fdb2a234248c02e9a5136602c3f07f7b8073c2.tar.gz | tar xz \
  && mv spin_codes-43fdb2a2*/spin ./spin && rm -rf spin_codes-43fdb2a2* || { log FETCH_FAIL; exit 1; }
cp /tmp/tbench/CMakeLists.txt /tmp/tbench/turbo_transpose_bench.cpp $D/
log "spin $(grep -m1 'project(spin' spin/CMakeLists.txt)"
cmake -S . -B build -DSPIN_TUNE=znver4 -DSPIN_ENABLE_AVX512=ON > cfg.log 2>&1 && cmake --build build --parallel 8 > build.log 2>&1 || { log BUILD_FAIL; tail -30 build.log >> $OUT; exit 1; }
B=$D/build/turbo_transpose_bench
log "bench sha256 $(sha256sum $B | cut -d' ' -f1)"
log "compiler $(/usr/bin/c++ --version | head -1)"
log "boost $(cat /sys/devices/system/cpu/cpufreq/boost) max_khz $(cat /sys/devices/system/cpu/cpu15/cpufreq/scaling_max_freq)"
LK="flock /tmp/prindal-addition-encoder-benchmark.lock flock /tmp/bare-spin-benchmark.lock flock /tmp/hypercat-benchmark.lock flock /tmp/hypercat-global-benchmark.lock taskset -c 15"
waitidle() { while pgrep -x lean >/dev/null || pgrep -x lake >/dev/null || pgrep -x cc1plus >/dev/null || pgrep -x ninja >/dev/null || pgrep -x make >/dev/null || pgrep -x cargo >/dev/null || pgrep -x rustc >/dev/null || pgrep -f pbuild.py >/dev/null || pgrep -f paperot.sh >/dev/null; do sleep 30; done; }
waitidle
echo "pass,mode,K,seed,calls,median_us,p10_us,p90_us,checksum" > $CSV
for K in 16384 65536 262144 1048576 4194304 16777216 67108864; do
  case $K in 16384|65536) C=2001;; 262144) C=1001;; 1048576) C=301;; 4194304) C=101;; 16777216) C=31;; *) C=11;; esac
  for pass in 1 2; do
    if [ $pass = 1 ]; then seeds="113 211 2027 7919"; else seeds="7919 2027 211 113"; fi
    for seed in $seeds; do
      r=$($LK $B $K $seed $C 2>&1 | tail -1)
      echo "$pass,$r" >> $CSV
    done
  done
  log "K=$K done"
done
log TBENCH_DONE
