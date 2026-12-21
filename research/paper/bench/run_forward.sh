#!/usr/bin/env bash
# Invoke in an isolated build directory containing the spin/ tree from 79d45b7f
# and forward.patch, forward.cpp, run_forward.sh. Run only when host is idle.
set -euo pipefail
cpu=${CPU:-15}
test ! -e build || { echo "Use a fresh build directory"; exit 1; }
exec 9>/tmp/prindal-rs8-campaign.lock
flock -n 9
for item in prindal-addition-encoder-benchmark bare-spin-benchmark hypercat-benchmark hypercat-global-benchmark; do
    exec {fd}>"/tmp/$item.lock"
    flock -n "$fd"
done
date -u
lscpu
g++ --version
cat /sys/devices/system/cpu/cpufreq/boost /sys/devices/system/cpu/cpu"$cpu"/cpufreq/scaling_{governor,max_freq}
sha256sum forward.cpp forward.patch run_forward.sh
git apply --check forward.patch
git apply forward.patch
cmake -S spin -B build -DCMAKE_BUILD_TYPE=Release -DSPIN_TUNE=znver4 -DSPIN_BUILD_TESTS=ON
cmake --build build -j 8
ctest --test-dir build --output-on-failure -j1
g++ -O3 -DNDEBUG -std=gnu++20 -mtune=znver4 -Ispin/include forward.cpp build/libspin.a -o forward
sha256sum forward build/libspin.a
for k in 65536 262144 262272 1048576 4194304; do
    taskset -c "$cpu" ./forward "$k" check 1
done
for k in 65536 262144 1048576 4194304; do
    for pass in 1 2 3; do
        echo "pass=$pass"
        for mode in info tout tin fwd; do
            taskset -c "$cpu" ./forward "$k" "$mode" 101
        done
    done
done
date -u
