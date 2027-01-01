#!/bin/bash
set -euo pipefail
export A=$PWD SRC=$PWD/../source
extra=()
if [[ "$1" == 1 ]]; then extra+=(scan.S); fi
# Keep v5 defines, flags and base.inc pin intact.
sed 's|"$A/bench.cpp"|"$A/bench.cpp" -I../orig -DSCAN='"$1"' prefix.S mix.S '"${extra[*]}"'|' ../orig/build.sh >build-current.sh
bash build-current.sh wide
sha256sum wide base.inc > binaries.sha256
objdump -dC -Mintel --no-show-raw-insn wide > compiled.txt
