set -euo pipefail
export TMPDIR=$PWD
d=$1;shift
mkdir "$d"
source guard.sh >"$d/host"
sha256sum --quiet -c setup.build
echo "$@" >"$d/args"
cp test_layout.cpp layout.h emit_layout.py sweep.sh "$d/"
python3 -B emit_layout.py "${@:4}" >layout.S
timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 test_layout.cpp base.o drive.o final.o scan.o phase.o spread.o layout.S -o testbin
sha256sum layout.S cases.inc variants.h testbin >"$d/build"
timeout 200 ./testbin "$1" "$2" $3 >"$d/log"
python3 -B stats.py "$d/log" cy l2_fills fpreg storeq dram_demand
