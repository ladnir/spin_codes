set -euo pipefail
ulimit -c 0
export TMPDIR=$PWD
x=$1
shift
mkdir "$x"
source guard.sh >"$x/host"
cp drive.cpp gen.py go.sh stats.py "$x"
echo "$@" >"$x/args"
sed -e '/^int main(/,$d' -e 's/,a(N),b(N)/,a(N+16),b(N+16)/' measure.cpp >trial.inc
python3 -B gen.py "${@:5}" >test.S
timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 drive.cpp base.S test.S -o run
sha256sum test.S cases.inc switch.inc trial.inc run >"$x/build"
timeout 200 ./run "$1" "$2" "$3" $4 >"$x/log"
python3 -B stats.py "$x/log"
