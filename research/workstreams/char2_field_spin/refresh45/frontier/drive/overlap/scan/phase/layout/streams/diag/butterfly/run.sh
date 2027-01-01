set -euo pipefail
ulimit -c 0
export TMPDIR=$PWD
d=$1;shift
mkdir "$d"
source guard.sh >"$d/host"
sha256sum --quiet -c setup.build
echo "$@" >"$d/args"
cp test.cpp bf.py run.sh "$d/"
python3 -B bf.py "${@:4}" >extra.S 2>"$d/model" || { cat "$d/model"; exit 1; }
timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 test.cpp base.o drive.o final.o scan.o phase.o spread.o rotated.o output.o candidate.o extra.S -o testbin
sha256sum extra.S cases.inc variants.h testbin >"$d/build"
timeout 200 ./testbin "$1" "$2" $3 >"$d/log"
python3 -B stats.py "$d/log" cy fpreg fpsched loadq
