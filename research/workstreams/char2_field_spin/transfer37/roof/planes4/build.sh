#!/bin/bash
source ../shared/guard.sh > build.info
export A=$PWD SRC=$PWD/../source
(cd ..; sha256sum --quiet -c inherited.sha256; cd source; sha256sum --quiet -c ../sources.sha256)
cp ../final/{outer.h,census.py} .
cp ../confirm/map.inc .
sed '/^struct Profile/,$d' ../confirm/bench.cpp > prelude.h
python3 -B planes.py
sed 's|gen_p3.S outer_\*.S gen_j\*.S|../final/gen_p3.S ../final/outer_mix_input1_1_128.S ../final/outer_mix_nt_1_128.S ../confirm/gen_j1.S planes.S|' ../final/flags.sh > flags.sh
timeout 100 bash flags.sh wide
objdump -d -Mintel --no-show-raw-insn wide > asm.txt
sha256sum wide base.inc asm.txt planes.S *h map.inc bench.cpp flags.sh > build.sha256
python3 -B audit.py > static.txt
cat static.txt
