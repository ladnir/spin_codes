set -euo pipefail
export TMPDIR=$PWD
d=$1
mkdir "$d"
source guard.sh >"$d/host"
echo "$@" >"$d/args"
cp phase.h checkphase.cpp counter.cpp tune.py spread.py bench.sh "$d/"
sha256sum --quiet -c <(head -5 diag.build)
python3 -B tune.py release "$2" >phase.S
python3 -B spread.py release "$3" >spread.S
flags=(-O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512)
asm=(base.S drive.S final.S scan.S phase.S spread.S)
timeout 90 g++-15 "${flags[@]}" checkphase.cpp "${asm[@]}" -o compare
timeout 90 g++-15 "${flags[@]}" counter.cpp "${asm[@]}" -o counter
sha256sum compare counter "${asm[@]}" >"$d/build"
for name in phase0 phase1 phase0r phase1r spread438;do
    echo "$name"
    objdump -Mintel "--disassemble=$name" compare |awk '/(rsp|push|pop|call)/{print} /[0-9a-f]+:/{n++} END{if(!n)exit 1;print n,"lines"}'
done >"$d/abi"
timeout 180 ./compare 113 271 577 997 1523 >"$d/log"
python3 -B confirm.py "$d/log"|tee "$d/stats"
timeout 120 ./counter >"$d/pmc"
python3 -B stats.py "$d/pmc" cy inst fpreg fpsched loadq storeq dram_demand l2_fills|tee "$d/counts"
