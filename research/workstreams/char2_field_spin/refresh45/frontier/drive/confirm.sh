set -euo pipefail
ulimit -c 0
export TMPDIR=$PWD
source guard.sh >confirm.host
sed '/^int main(/,$d' measure.cpp >trial.inc
python3 -B emit16.py 512 128 >base.S
python3 -B emit438.py >drive.S
timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 confirm.cpp base.S drive.S -o confirm
sha256sum confirm.cpp fast438.h emit438.py trial.inc drive.S base.S confirm >confirm.build
timeout 180 ./confirm 113 271 577 997 1523 >confirm.log
python3 -B confirm.py confirm.log | tee confirm.stats
