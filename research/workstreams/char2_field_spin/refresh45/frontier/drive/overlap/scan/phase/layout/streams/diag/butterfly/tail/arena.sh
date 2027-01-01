set -euo pipefail
export TMPDIR=$PWD
ulimit -c 0
d=$1
mkdir "$d"
source guard.sh >"$d/host"
sha256sum --quiet -c setup.build
shift
echo "$@" >"$d/args"
cp arena.cpp arena.sh "$d/"
timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 arena.cpp base.o drive.o final.o scan.o phase.o spread.o rotated.o output.o candidate.o refresh.o quick.S -o measure
sha256sum measure quick.S refresh.S candidate.S rotated.S output.S >"$d/build"
timeout 240 ./measure "$@" >"$d/log" 2>"$d/pages"
python3 -B analyze.py "$d/log" >"$d/stats"
head -9 "$d/stats"
