#!/usr/bin/env bash
set -euo pipefail
ulimit -c 0
source guard.sh >confirm-host.txt
cat /sys/devices/system/cpu/cpu2/cpufreq/boost >>confirm-host.txt
clang++-21 --version >>confirm-host.txt
export TMPDIR="$PWD"
timeout 120 g++-15 -O2 -std=c++20 -march=znver4 -fsanitize=undefined -fno-sanitize-recover=all main.cpp -o sanitized
timeout 60 ./sanitized >sanitized.txt
for compiler in g++-15 clang++-21; do
  timeout 90 "$compiler" -O3 -std=c++20 -march=znver4 -Wno-unknown-attributes main.cpp -o raw
  sha256sum raw >"$compiler.sha256"
  timeout 30 ./raw >"$compiler.small"
  timeout 180 ./raw 23 >"$compiler.confirm"
  python3 -B report.py "$compiler.confirm" | tee "$compiler.summary"
done
