#!/bin/bash
# Start beside the pinned integrated build and previous paired controls.
set -euo pipefail
test ! -e adapter && test ! -e check-src && test ! -e audit && test ! -e confirm || exit 1
# Snapshot the spin/ directory at the repository root, including generators.
set -euo pipefail
test -f spin/CMakeLists.txt
for d in asm cpp;do
 v=OFF;if test "$d" = cpp;then v=ON;fi
 cmake -S spin -B "$d" -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_EXPORT_COMPILE_COMMANDS=ON -DSPIN_BUILD_TESTS=ON -DSPIN_BUILD_BENCHMARKS=OFF -DSPIN_TUNE=znver4 -DSPIN_GENERATED_INNER=ON -DSPIN_GENERATED_OUTER=ON -DSPIN_GENERATED_INTRINSICS=$v >"$d-config.log" 2>&1
 cmake --build "$d" -j10 >"$d-build.log" 2>&1
 echo built $d
done
( . ../locks
for d in asm cpp; do
 taskset -c 15 ctest --test-dir "$d" -j1 --output-on-failure >"$d-tests.log" 2>&1
 tail -7 "$d-tests.log"
done
)
python3 stage.py >stage.log 2>&1
python3 checks.py >checks.log 2>&1
( . ../locks; timeout 30 taskset -c 15 check-src/check -k 1048704 -nt -paired )
bash measure.sh audit
bash measure.sh confirm
python3 report.py .
