#!/bin/bash
set -euo pipefail
source ../shared/guard.sh > build.info
export A=$PWD SRC=$PWD/../source
cp ../shared/{prefix.S,scan.S,mix.S,train.py,hints.py,schedule.py,census.py} .
cp ../pressure/{generate.py,combine.in,bench.cpp,run.sh,cached.sh,verify.py} .
python3 -B generate.py
python3 -B "${1:-epoch}.py" > layout.txt
sed 's|"$A/bench.cpp"|"$A/bench.cpp" -I../shared gen_p3.S gen_m0.S gen_s17.S gen_s19.S gen_spipe*.S|' ../shared/build.sh > flags.sh
bash flags.sh wide
sha256sum base.inc wide gen*.* *.inc > build.sha256
objdump -d -Mintel --no-show-raw-insn wide > asm.txt
sha256sum asm.txt > disassembly.sha256
python3 -B model.py > static.txt
# Cached build uses the same selected kernels as the streaming build.
sed -i 's/gen_\\\*.S/gen_m0.S/;s/gen_p\*.S gen_s\*.S cached_gen_m\*.S/cached_gen_m0.S/' cached.sh
