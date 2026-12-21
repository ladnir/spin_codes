set -euo pipefail
test -f spin/CMakeLists.txt
for d in cpp asm;do
 v=OFF;if test "$d" = cpp;then v=ON;fi
 cmake -S spin -B "$d" -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_EXPORT_COMPILE_COMMANDS=ON -DSPIN_BUILD_TESTS=ON -DSPIN_BUILD_BENCHMARKS=OFF -DSPIN_TUNE=znver4 -DSPIN_GENERATED_INNER=ON -DSPIN_GENERATED_OUTER=ON -DSPIN_GENERATED_INTRINSICS=$v >"$d-config.log" 2>&1
 cmake --build "$d" -j10 >"$d-build.log" 2>&1
 echo built $d
done
. ../locks
for d in cpp asm; do
 taskset -c 15 ctest --test-dir "$d" -j1 --output-on-failure >"$d-tests.log" 2>&1
 tail -7 "$d-tests.log"
done
