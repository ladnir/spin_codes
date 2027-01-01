set -euo pipefail
ulimit -c 0
export TMPDIR=$PWD
source guard.sh >profile.host
sha256sum --quiet -c confirm.build
timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 profile.cpp base.S drive.S -o profile
sha256sum profile.cpp profile.sh counters.h profile >profile.build
timeout 100 ./profile >profile.log
python3 -B stats.py profile.log cy inst loads loadq fpreg fpsched dram_fills | tee profile.stats
timeout 120 ./confirm 577 271 113 >repeat.log
python3 -B confirm.py repeat.log | tee repeat.stats
