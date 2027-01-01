set -euo pipefail
export TMPDIR=$PWD
d=$1
mkdir "$d"
source guard.sh >"$d/host"
echo "$@" >"$d/args"
cp rotated.h verify_layout.cpp profile_layout.cpp emit_layout.py release.sh "$d/"
sha256sum --quiet -c setup.build
python3 -B emit_layout.py release >rotated.S
flags=(-O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512)
asm=(base.S drive.S final.S scan.S phase.S spread.S rotated.S)
timeout 90 g++-15 "${flags[@]}" verify_layout.cpp "${asm[@]}" -o compare
timeout 90 g++-15 "${flags[@]}" profile_layout.cpp "${asm[@]}" -o counter
sha256sum compare counter "${asm[@]}" >"$d/build"
for name in rot_v0_0 rot_v0_0r rot_v0_1 rot_v0_1r rot_end rot_scan;do
    echo "$name"
    objdump -Mintel "--disassemble=$name" compare |awk '/(rsp|push|pop|call)/{print} /[0-9a-f]+:/{n++} END{if(!n)exit 1;print n,"lines"}'
done >"$d/abi"
timeout 180 ./compare 113 271 577 997 1523 >"$d/log"
python3 -B confirm.py "$d/log"|tee "$d/stats"
timeout 120 ./counter >"$d/pmc"
python3 -B stats.py "$d/pmc" cy inst fpreg fpsched loadq storeq dram_demand l2_fills L1D_miss_L2|tee "$d/counts"
