set -euo pipefail
ulimit -c 0
export TMPDIR=$PWD
d=$1
shift
mkdir "$d"
source guard.sh >"$d/host"
echo "$@" >"$d/args"
cp gen.py trial.cpp go.sh "$d"
sed -e '/^int main(/,$d' -e 's/,a(N),b(N)/,a(N+16),b(N)/' measure.cpp >trial.inc
python3 -B gen.py "${@:4}" >mix.S 2>"$d/model"
timeout 100 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 trial.cpp base.S drive.S mix.S -o trial
sha256sum mix.S variants.h cases.inc trial >"$d/build"
timeout 180 ./trial "$1" "$2" $3 >"$d/log"
python3 -B stats.py "$d/log" cy fpreg fpsched loadq storeq
