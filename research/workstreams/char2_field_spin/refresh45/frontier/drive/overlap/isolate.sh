set -euo pipefail
ulimit -c 0
export TMPDIR=$PWD
source guard.sh >split.host
sed '/^int main(/,$d' measure.cpp >trial.inc
python3 -B emit438.py >drive.S
python3 -B emit16.py 512 128 >base.S
timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 split.cpp base.S drive.S -o split
sha256sum split drive.S base.S trial.inc >split.build
timeout 90 ./split >split.log
python3 -B stats.py split.log cy inst fpreg fpsched loadq storeq dram_fills l2_fills
