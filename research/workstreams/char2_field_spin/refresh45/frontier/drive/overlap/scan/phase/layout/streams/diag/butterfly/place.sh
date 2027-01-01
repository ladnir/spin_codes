set -euo pipefail
export TMPDIR=$PWD
ulimit -c 0
source guard.sh >place.host
sha256sum --quiet -c c1/build
while read -r label flags;do
    python3 -B bf.py release "$flags" >picked.S 2>"$label.model"
    python3 -B place.py "$label" >placement.S
    timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 test.cpp base.o drive.o final.o scan.o phase.o spread.o rotated.o output.o candidate.o placement.S -o "$label"
    objdump -d "$label"|grep -E '^[0-9a-f]+ <pos[0-9]+>:' >"$label.addr"
    cmp orig.addr "$label.addr"
    sha256sum picked.S placement.S cases.inc variants.h "$label" >"$label.build"
    : >"$label.log"
done <labels
for label in orig narrow fused fast lighter control control lighter fast fused narrow orig;do
    timeout 90 "./$label" 8 43 113 >>"$label.log"
done
