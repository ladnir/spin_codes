#!/bin/bash
source ../shared/guard.sh > build.info
export A=$PWD SRC=$PWD/../source
(cd ..; sha256sum --quiet -c inherited.sha256; cd source; sha256sum --quiet -c ../sources.sha256)
cp ../final/{outer.h,census.py,model.py} .
python3 -B emit.py "$1" > layout.txt
sed 's|gen_p3.S outer_\*.S|../final/gen_p3.S ../final/outer_mix_input1_1_128.S ../final/outer_mix_nt_1_128.S|' ../final/flags.sh > flags.sh
timeout 100 bash flags.sh wide
objdump -d -Mintel --no-show-raw-insn wide > asm.txt
python3 -B model.py > static.txt
sha256sum wide base.inc asm.txt *.S map.inc cases.inc bench.cpp flags.sh > build.sha256
head -3 static.txt
