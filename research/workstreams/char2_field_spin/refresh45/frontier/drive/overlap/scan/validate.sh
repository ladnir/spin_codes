set -euo pipefail
ulimit -c 0
export TMPDIR=$PWD
d=$1
shift
mkdir "$d"
source guard.sh >"$d/host"
cp inner.h gen.py validate.cpp validate.sh "$d"
sed '/^int main(/,$d' measure.cpp >trial.inc
python3 -B emit438.py >drive.S
python3 -B emit16.py 512 128 >base.S
python3 -B emit_mix.py >final.S
python3 -B gen.py release >scan.S 2>"$d/model"
timeout 100 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 validate.cpp base.S drive.S final.S scan.S -o compare
sha256sum compare scan.S final.S drive.S base.S trial.inc >"$d/build"
timeout 220 ./compare "$@" >"$d/log"
python3 -B confirm.py "$d/log" | tee "$d/stats"
