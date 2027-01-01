set -euo pipefail
export TMPDIR=$PWD
d=$1;shift
mkdir "$d"
source guard.sh >"$d/host"
echo "$@" >"$d/args"
cp hint.sh spread.py "$d/"
sed 's/#include "mixed.h"/#include "inner.h"/' trial.cpp >hint.cpp
python3 -B spread.py "${@:3}" >hint.S
timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 hint.cpp base.S drive.S final.S scan.S hint.S -o hb
sha256sum hb hint.cpp hint.S cases.inc variants.h >"$d/build"
timeout 160 ./hb "$1" 10 $2 >"$d/log"
python3 -B stats.py "$d/log" cy dram_demand
