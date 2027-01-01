set -euo pipefail
export TMPDIR=$PWD
ulimit -c 0
d=$1
mkdir "$d"
source guard.sh >"$d/host"
sha256sum --quiet -c setup.build
shift
echo "$@" >"$d/args"
cp screen.cpp fold.py sweep.sh stats_tail.py "$d/"
python3 -B fold.py "${@:4}" >test.S
timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 screen.cpp base.o drive.o final.o scan.o phase.o spread.o rotated.o output.o candidate.o refresh.o test.S -o sweep
sha256sum sweep test.S variants.h cases.inc refresh.S candidate.S rotated.S output.S >"$d/build"
timeout 240 ./sweep "$1" "$2" $3 >"$d/log"
python3 -B stats_tail.py "$d"
