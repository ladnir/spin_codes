#!/bin/bash
# Turbo rows for the encoder comparison and ordinary-encoding tables, SPIN 0.4.4.
set -u
exec 9>/tmp/prindal-rs8-campaign.lock; flock -x 9
D=~/turbo/spin044bench; rm -rf $D; mkdir -p $D; cd $D
curl -sL https://github.com/ladnir/spin_codes/archive/79d45b7feeabe4d9a8a0df3e6613665ed17fc8cf.tar.gz | tar xz && mv spin_codes-*/spin ./spin && rm -rf spin_codes-* || { echo FETCH_FAIL; exit 1; }
cp /tmp/tbench/CMakeLists.txt /tmp/tbench/*.cpp .
cmake -S . -B build -DSPIN_TUNE=znver4 > cfg.log 2>&1 && cmake --build build --target cmp_bench --parallel 8 > build.log 2>&1 || { echo BUILD_FAIL; tail -20 build.log; exit 1; }
echo "spin $(grep -m1 'project(spin' spin/CMakeLists.txt) sha256 $(sha256sum build/cmp_bench | cut -d' ' -f1)"
LK="flock /tmp/prindal-addition-encoder-benchmark.lock flock /tmp/bare-spin-benchmark.lock flock /tmp/hypercat-benchmark.lock flock /tmp/hypercat-global-benchmark.lock taskset -c 15"
for k in 65536 262144 1048576; do
  $LK build/cmp_bench $k info 1
  for p in 1 2 3; do for m in tout tin fwd; do $LK build/cmp_bench $k $m 101; done; done
done
echo CMP_DONE
