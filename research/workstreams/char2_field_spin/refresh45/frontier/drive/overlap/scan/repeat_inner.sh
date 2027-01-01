set -euo pipefail
ulimit -c 0
export TMPDIR=$PWD
source guard.sh >repeat.host
sha256sum --quiet -c c3/build
timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 profile_inner.cpp base.S drive.S final.S scan.S -o profile
sha256sum profile profile_inner.cpp counters.h >profile.build
timeout 100 ./profile >profile.log
python3 -B stats.py profile.log cy inst loads stores loadq storeq fpreg fpsched dram_fills l2_fills | tee profile.stats
objdump -Mintel --disassemble=stream438 compare | grep -E '(rsp|push|pop|call)' | tee abi.txt
test "$(wc -l <abi.txt)" -eq 9
if grep -Eq 'call|[xyz]mm' abi.txt; then exit 1; fi
timeout 150 ./compare 577 271 113 >repeat.log
python3 -B confirm.py repeat.log | tee repeat.stats
