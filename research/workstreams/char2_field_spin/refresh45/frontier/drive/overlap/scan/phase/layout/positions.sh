set -euo pipefail
export TMPDIR=$PWD
source guard.sh >positions.host
sha256sum --quiet -c c1/build
for i in 0 2; do cat /sys/devices/system/cpu/cpu2/cache/index$i/{type,size,number_of_sets,ways_of_associativity,coherency_line_size}; done >cache.info
flags=(-O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512)
asm=(base.o drive.o final.o scan.o phase.o spread.o rotated.S)
timeout 90 g++-15 "${flags[@]}" locality.cpp "${asm[@]}" -o model
timeout 60 ./model |tee locality.log
for m in old rot;do
    python3 -B positions.py "$m" >pos.S
    timeout 90 g++-15 "${flags[@]}" test_layout.cpp "${asm[@]}" pos.S -o "$m"
    objdump -d "$m"|grep -E '^[0-9a-f]+ <pos[0-9]+>:' >"$m.addr"
    cmp old.addr "$m.addr"
    sha256sum pos.S cases.inc variants.h "$m" >"$m.build"
done
for m in old rot rot old;do
    timeout 100 "./$m" 12 67 113 >>"$m.log"
done
