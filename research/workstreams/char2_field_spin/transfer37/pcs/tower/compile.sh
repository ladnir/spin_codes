#!/bin/bash
source env.sh
if ! grep -q 'include "fold.h"' gf37.cpp; then
    printf '\n#include "fold.h"\n' >>gf37.cpp
fi
bash native.sh >native.log 2>&1 || { tail -35 native.log; exit 1; }
python3 -B emit.py >tower.S
gcc-15 -c tower.S
ar rcs libgf37.a tower.o
touch hc/hypercat/src/bin/pcs37.rs
bash build.sh
objdump -d -Mintel --no-show-raw-insn -C gf37.o >listed.txt
