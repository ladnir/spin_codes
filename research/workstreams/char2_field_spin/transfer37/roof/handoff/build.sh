#!/bin/bash
source ../shared/guard.sh > build.info
export A=$PWD SRC=$PWD/../source
(cd ..; sha256sum --quiet -c inherited.sha256; cd source; sha256sum --quiet -c ../sources.sha256)
cp ../final/{outer.h,census.py} .
cp ../confirm/map.inc .
sed -E 's/4\*\[38(, 38)*\]\[v\]/4*38/' ../final/verify.py > verify.py
python3 -B emit.py "$1"
sed 's|gen_p3.S outer_\*.S gen_j\*.S|../final/gen_p3.S ../final/outer_mix_input1_1_128.S ../final/outer_mix_nt_1_128.S ../confirm/gen_j1.S pipe.S|' ../final/flags.sh > flags.sh
timeout 100 bash flags.sh wide
objdump -d -Mintel --no-show-raw-insn wide > asm.txt
sha256sum wide base.inc asm.txt pipe.S *.h map.inc cases.inc bench.cpp flags.sh emit.py > build.sha256
python3 -B audit.py > static.txt
cat static.txt
