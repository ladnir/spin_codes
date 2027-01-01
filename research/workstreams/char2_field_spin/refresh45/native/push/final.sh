set -euo pipefail
ulimit -c 0
out=$1
shift
mkdir "$out"
source guard.sh >"$out/host"
export TMPDIR=$PWD
sed '/^int main(/,$d' main.cpp >reference.inc
python3 -B emit.py >fast.S
timeout 90 g++-15 -O3 -march=znver4 -std=c++20 bench.cpp fast.S -o fast
sha256sum emit.py bench.cpp packed45.h fast.S fast reference.inc >"$out/build"
timeout 240 ./fast "$@" >"$out/log"
if (( $# ));then python3 -B stats.py "$out/log" | tee "$out/summary"; fi
