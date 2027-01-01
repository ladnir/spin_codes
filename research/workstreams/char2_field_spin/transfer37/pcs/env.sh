set -euo pipefail
umask 077
source "$HOME/.cargo/env"
export HYPERCAT_SPIN_SOURCE="$PWD/spin" HYPERCAT_SPIN_TUNE=znver4
export CXX=g++-15 CC=gcc-15 CXXFLAGS="-O3 -march=znver4" CMAKE_BUILD_PARALLEL_LEVEL=4
export RUSTFLAGS="-C target-cpu=znver4 -L native=$PWD"
export RAYON_NUM_THREADS=1 CARGO_BUILD_JOBS=4
export features=spin-pcs,b8-backend-native,b128-backend-native
test "$(df -B1 --output=avail .|tail -1)" -gt 21491613696
