#!/bin/bash
source guard.sh > final-build.info
export A=$PWD SRC=$PWD/../source
python3 -B final.py
sed -e 's|prefix.S mix.S scan.S|linear.S mix.S burst.S cache.S pretend.S pretendmix.S pretendcached.S pretendscan.S|' -e 's|bench.cpp|final.cpp|' build-current.sh > last.sh
bash last.sh wide
sha256sum wide base.inc final.cpp linear.S burst.S cache.S pretend*.S > final.sha256
objdump -dC -Mintel --no-show-raw-insn wide > last.txt
