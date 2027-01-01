set -euo pipefail
export TMPDIR=$PWD
d=$1;shift
mkdir "$d"
source guard.sh >"$d/host"
sha256sum --quiet -c setup.build
echo "$@" >"$d/args"
cp screen.cpp streams.h streams.py sweep.sh "$d/"
python3 -B streams.py "${@:4}" >extra.S
timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 screen.cpp base.o drive.o final.o scan.o phase.o spread.o rotated.o extra.S -o testbin
sha256sum extra.S cases.inc variants.h testbin >"$d/build"
timeout 200 ./testbin "$1" "$2" $3 >"$d/log"
python3 -B stats.py "$d/log" cy l2_fills fpreg storeq
