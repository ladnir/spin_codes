#!/bin/bash
set -euo pipefail
source ../shared/guard.sh > build.info
export A=$PWD SRC=$PWD/../source
cp ../shared/{prefix.S,scan.S,mix.S,train.py,hints.py,schedule.py,census.py} .
cp ../pressure/{generate.py,combine.in,run.sh} .
cp ../epoch/{epoch.py,balance.py,front.py} .
python3 -B generate.py
python3 -B design.py "$1" > layout.txt
sed 's|"$A/bench.cpp"|"$A/bench.cpp" -I../shared gen_p3.S outer_*.S|' ../shared/build.sh > flags.sh
bash flags.sh wide
sha256sum base.inc wide gen_p3.S outer_*.S *.inc > build.sha256
objdump -d -Mintel --no-show-raw-insn wide > asm.txt
sha256sum asm.txt > disassembly.sha256
python3 -B model.py > static.txt
