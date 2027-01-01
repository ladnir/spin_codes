set -euo pipefail
ulimit -c 0
source guard.sh >match.host
export TMPDIR=$PWD
for s in 32 64 45;do
    args=()
    if (( s==45 ));then
        sed '/^int main(/,$d' large/bench.cpp >trial.inc
        asm=large/fast.S
        args=(-Ilarge -DID=2)
    else
        sed '/^int main(/,$d' measure.cpp >trial.inc
        asm=second.512_$((2*s)).S
        args=(-DWIDTH=$((2*s)) -DREGIONS=512 -DID=$((s/32-1)))
    fi
    rename=()
    for sym in carry0 carry2 carry3 emit8 fft0 fft128;do rename+=("-D$sym=${sym}_$s");done
    timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DSCAN -Draw=raw$s -Drefresh45_dense=dense$s -Dsetup=setup$s -Dmeasure=measure$s "${args[@]}" "${rename[@]}" -c match.cpp -o match$s.o
    g++-15 "${rename[@]}" -c "$asm" -o asm$s.o
done
timeout 120 g++-15 -std=gnu++20 -O3 -march=znver4 -DNDEBUG -Wno-ignored-attributes -ffunction-sections \
  -DHDGROUP_SUBFIELD=1 -DHDGROUP_FUSE_LAST=1 -DHDGROUP_BYTE_KEYS=1 -DHD_SUMRANK_BYTE_KEYS=1 \
  -DHDGROUP_INNER=5 -DHDGROUP_FUSE_REFRESH=1 -DHDGROUP_NATIVE_OUTPUT=1 -DHDGROUP_TOEPLITZ=1 \
  -I. -Isource -Ishared -Iconfirmrun match.cpp match*.o asm*.o tune/*.S check/pipe.S confirmrun/lanes.S -Wl,--gc-sections -o match
sha256sum match.cpp match.sh match*.o asm*.o match >match.build
timeout 150 ./match >match.log
BURST=1 timeout 150 ./match >burst.log
python3 -B compare.py match.log burst.log
