set -euo pipefail
python3 prepare.py
gcc -c advance.S -o advance.o
cmake -S spin -B asm -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_EXPORT_COMPILE_COMMANDS=ON -DSPIN_BUILD_TESTS=OFF -DSPIN_BUILD_BENCHMARKS=OFF -DSPIN_TUNE=znver4 -DSPIN_GENERATED_INNER=ON -DSPIN_GENERATED_OUTER=ON >configure.log 2>&1
cmake --build asm -j8 >build.log 2>&1
