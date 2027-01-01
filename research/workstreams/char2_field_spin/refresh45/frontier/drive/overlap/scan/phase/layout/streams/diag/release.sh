set -euo pipefail
export TMPDIR=$PWD
d=$1
mkdir "$d"
source guard.sh >"$d/host"
sha256sum --quiet -c setup.build
echo "$@" >"$d/args"
cp validate.cpp pmc.cpp diag.h diag.py release.sh "$d/"
python3 -B diag.py release "$2" >candidate.S 2>"$d/model"
flags=(-O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512)
obj=(base.o drive.o final.o scan.o phase.o spread.o rotated.o output.o candidate.S)
timeout 90 g++-15 "${flags[@]}" validate.cpp "${obj[@]}" -o compare
timeout 90 g++-15 "${flags[@]}" pmc.cpp "${obj[@]}" -o counter
sha256sum compare counter candidate.S rotated.S output.S >"$d/build"
for name in diag_scan rot_scan; do
    echo "$name"
    objdump -Mintel "--disassemble=$name" compare |awk '/(rsp|push|pop|call)/{print} /[0-9a-f]+:/{n++} END{if(!n)exit 1;print n,"lines"}'
done >"$d/abi"
timeout 180 ./compare 113 271 577 997 1523 >"$d/log"
python3 -B confirm.py "$d/log"|tee "$d/stats"
timeout 150 ./counter >"$d/pmc"
python3 -B stats.py "$d/pmc" cy inst fpreg fpsched loadq storeq dram_demand l2_fills L1D_miss_L2 |tee "$d/counts"
