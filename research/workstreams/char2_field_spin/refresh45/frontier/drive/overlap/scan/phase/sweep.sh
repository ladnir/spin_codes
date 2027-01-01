set -euo pipefail
export TMPDIR=$PWD
d=$1
shift
mkdir "$d"
source guard.sh >"$d/host"
echo "$@" >"$d/args"
cp tune.py sweep.sh test.cpp "$d/"
python3 -B tune.py "${@:4}" >tune.S 2>"$d/model"
timeout 120 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 test.cpp base.S drive.S final.S scan.S tune.S -o testbin
sha256sum tune.S cases.inc variants.h testbin >"$d/build"
timeout 200 ./testbin "$1" "$2" $3 >"$d/log"
python3 -B stats.py "$d/log" cy fpreg fpsched loadq storeq
