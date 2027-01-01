set -euo pipefail
export TMPDIR=$PWD
source guard.sh >place.host
sha256sum --quiet -c c1/build
for label in original batch;do
    python3 -B place.py "$label" >placement.S
    timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 screen.cpp base.o drive.o final.o scan.o phase.o spread.o rotated.o placement.S -o "$label"
    objdump -d "$label"|grep -E '^[0-9a-f]+ <pos[0-9]+_[01]>:' >"$label.addr"
    cmp original.addr "$label.addr"
    sha256sum placement.S cases.inc variants.h "$label" >"$label.build"
    : >"$label.log"
done
for label in original batch batch original;do
    timeout 90 "./$label" 12 36 113 >>"$label.log"
done
