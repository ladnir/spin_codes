#!/bin/bash
source ../shared/guard.sh > build.info
export A=$PWD SRC=$PWD/../source
(cd ..; sha256sum -c --quiet inherited.sha256; cd source; sha256sum -c --quiet ../sources.sha256)
sed '/^struct Profile/,$d' ../final/bench.cpp > prelude.h
cp ../final/{map.inc,outer.h} .
python3 -B emit.py
sed -e 's|"$A/bench.cpp"|"$A/probe.cpp"|' -e 's|gen_p3.S outer_\*.S gen_j\*.S|../final/gen_p3.S ../final/outer_mix_input1_1_128.S ../final/outer_mix_nt_1_128.S ../final/gen_j3.S probe.S|' ../final/flags.sh > flags.sh
timeout 100 bash flags.sh wide
python3 -B emit.py audit > audit.txt
cat audit.txt
sha256sum wide base.inc *.h *.inc probe.S probe.cpp emit.py flags.sh > build.sha256
