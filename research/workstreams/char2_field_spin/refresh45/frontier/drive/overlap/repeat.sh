set -euo pipefail
ulimit -c 0
export TMPDIR=$PWD
source guard.sh >repeat.host
sha256sum --quiet -c c2/build
timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 profile_mix.cpp base.S drive.S final.S -o profile
sha256sum profile profile_mix.cpp counters.h >profile.build
timeout 100 ./profile >profile.log
python3 -B stats.py profile.log cy inst loads stores loadq storeq fpreg fpsched dram_fills l2_fills | tee profile.stats
for f in mixed0 mixed0r mixed1 mixed1r;do
    echo "$f"
    objdump -Mintel "--disassemble=$f" compare |awk '/(push|pop|rsp|call)/{print;bad=1} /[0-9a-f]+:/{n++} END{if(!n||bad)exit 1;print n,"disassembly lines"}'
done | tee abi.txt
timeout 150 ./compare 577 271 113 >repeat.log
python3 -B confirm.py repeat.log | tee repeat.stats
