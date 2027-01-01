#!/bin/bash
set -euo pipefail
ulimit -v 5200000
ulimit -f 49152
: "$SRC" "$A"
# Screen both the build directory and any host-backed source volume.
for dir in . "$A"; do
    if [ "$(df -B1 --output=avail "$dir" | tail -1)" -lt 21491613696 ]; then
        echo "Not enough free space on $dir" >&2
        exit 1
    fi
done
# Compile the pinned plan, encoder, reference and input/checksum only.
head -n 532 "$SRC/hd_grouped_forward.cpp" > base.inc
echo 'd893932ff373abfce23e4527715edc405d832ed7002d9e016e769e026e8ca745  base.inc' | sha256sum -c -
arch=(-mavx2 -mgfni -mtune=alderlake)
case "$1" in
    wide) arch+=(-mavx512f -mavx512bw -mavx512vl -mavx512dq -mtune=znver4);;
    testwide) arch+=(-DCHECK_WIDE);;
    split) ;;
    *) exit 2;;
esac
g++-15 -std=gnu++20 -O3 -DNDEBUG -Wno-ignored-attributes -Wno-psabi -ffunction-sections -Wl,--gc-sections \
  -DHDGROUP_SUBFIELD=1 -DHDGROUP_FUSE_LAST=1 -DHDGROUP_BYTE_KEYS=1 -DHD_SUMRANK_BYTE_KEYS=1 \
  -DHDGROUP_INNER=5 -DHDGROUP_FUSE_REFRESH=1 -DHDGROUP_NATIVE_OUTPUT=1 -DHDGROUP_TOEPLITZ=1 \
  -I. -I"$SRC" "$A/bench.cpp" -o "$1" "${arch[@]}" -fmax-errors=3
