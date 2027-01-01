#!/bin/bash
source ../shared/guard.sh > build.info
export A=$PWD SRC=$PWD/../source
cp ../shared/{prefix.S,scan.S,mix.S,train.py,hints.py,schedule.py,census.py} .
python3 -B window.py
sed 's|"$A/bench.cpp"|"$A/bench.cpp" -I../shared gen_*.S|' ../shared/build.sh > flags.sh
bash flags.sh wide
sha256sum base.inc wide gen*.* *.inc > build.sha256
objdump -d -Mintel --no-show-raw-insn wide > asm.txt
python3 -B pressure_win.py > static.txt
