#!/bin/bash
set -euo pipefail
export A=$PWD SRC=$PWD/../source
source ../shared/guard.sh > build.info
cp ../shared/{train.py,hints.py,scan.S,prefix.S,mix.S} .
python3 -B kernels.py
sed 's|"$A/bench.cpp"|"$A/bench.cpp" -I../shared -I../shared/peach linear.S mix.S cache.S burst.S half.S compact.S|' ../shared/build.sh > flags.sh
bash flags.sh wide
sha256sum base.inc wide *.S > generated.sha256
objdump -d -Mintel --no-show-raw-insn --disassemble=scan128 wide > scan128.txt
