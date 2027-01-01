#!/bin/bash
source ../shared/guard.sh > build.info
export A=$PWD SRC=$PWD/../source
cp ../tune/{bench.cpp,outer.h,gen_s17.S,gen_p3.S,run.sh,census.py,outer_mix_input1_1_128.S,outer_mix_nt_1_128.S,outer_mix_cache1_1_128.S,outer_mix_wb_1_128.S} .
cp ../epoch/{epoch.py,balance.py,front.py} .
python3 -B joint.py "$1" > layout.txt
sed -e 's/outer_\*.S/outer_*.S gen_j*.S/' ../tune/flags.sh > flags.sh
timeout 100 bash flags.sh wide
sha256sum base.inc wide *.S *.inc > build.sha256
objdump -d -Mintel --no-show-raw-insn wide > asm.txt
sha256sum asm.txt > disassembly.sha256
python3 -B model.py > static.txt
