set -euo pipefail
export TMPDIR=$PWD
ulimit -c 0
d=$1
mkdir "$d"
source guard.sh >"$d/host"
sha256sum --quiet -c setup.build
shift
echo "$@" >"$d/args"
cp trace.cpp trace.sh "$d/"
timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 trace.cpp base.o drive.o final.o scan.o phase.o spread.o rotated.o output.o candidate.o refresh.o -o measure
sha256sum measure refresh.S candidate.S rotated.S output.S >"$d/build"
timeout 240 ./measure "$@" >"$d/log"
wc -l "$d/log"
