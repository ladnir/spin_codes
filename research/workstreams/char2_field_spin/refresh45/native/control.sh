set -euo pipefail
ulimit -c 0
source guard.sh >control-host.txt
export TMPDIR="$PWD"
(cd source; sha256sum --quiet -c ../sources.sha256)
head -n 532 source/hd_grouped_forward.cpp >base.inc
echo 'd893932ff373abfce23e4527715edc405d832ed7002d9e016e769e026e8ca745  base.inc' | sha256sum -c -
timeout 120 g++-15 -std=gnu++20 -O3 -march=znver4 -DNDEBUG -Wno-ignored-attributes -ffunction-sections \
  -DHDGROUP_SUBFIELD=1 -DHDGROUP_FUSE_LAST=1 -DHDGROUP_BYTE_KEYS=1 -DHD_SUMRANK_BYTE_KEYS=1 \
  -DHDGROUP_INNER=5 -DHDGROUP_FUSE_REFRESH=1 -DHDGROUP_NATIVE_OUTPUT=1 -DHDGROUP_TOEPLITZ=1 \
  -I. -Isource -Ishared -Iconfirmrun control.cpp tune/*.S check/pipe.S confirmrun/lanes.S -Wl,--gc-sections -o control
timeout 90 ./control >control.txt
python3 -B - <<'PY'
import statistics
s={}
for line in open('control.txt'):
    seed,i,ms,tag=line.split()
    s.setdefault(seed,[]).append(float(ms))
assert len(s)==3 and all(len(v)==23 for v in s.values())
print({k:statistics.median(v) for k,v in s.items()})
PY
