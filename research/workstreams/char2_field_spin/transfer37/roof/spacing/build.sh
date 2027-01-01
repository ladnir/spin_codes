#!/bin/bash
source ../shared/guard.sh > build.info
export A=$PWD SRC=$PWD/../source
(cd ..; sha256sum --quiet -c inherited.sha256; cd source; sha256sum --quiet -c ../sources.sha256)
cp ../final/{outer.h,census.py} .
cp ../check/{decl.h,wrap.h,run.sh,verify.py} .
python3 -B emit.py "$1"
sed 's|gen_p3.S outer_\*.S gen_j\*.S|../check/pipe.S lanes.S|' ../final/flags.sh > flags.sh
timeout 100 bash flags.sh wide
objdump -d -Mintel --no-show-raw-insn wide > asm.txt
sha256sum wide base.inc asm.txt lanes.S *.h map.inc cases.inc bench.cpp flags.sh emit.py audit.py > build.sha256
python3 -B audit.py > static.txt
head -5 static.txt
