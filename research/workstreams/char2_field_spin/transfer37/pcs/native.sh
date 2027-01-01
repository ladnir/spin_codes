#!/bin/bash
source env.sh
head -n 532 source/hd_grouped_forward.cpp > base.inc
echo 'd893932ff373abfce23e4527715edc405d832ed7002d9e016e769e026e8ca745  base.inc' | sha256sum -c -
timeout 120 g++-15 -std=gnu++20 -O3 -march=znver4 -DNDEBUG -Wno-ignored-attributes -ffunction-sections \
  -DHDGROUP_SUBFIELD=1 -DHDGROUP_FUSE_LAST=1 -DHDGROUP_BYTE_KEYS=1 -DHD_SUMRANK_BYTE_KEYS=1 \
  -DHDGROUP_INNER=5 -DHDGROUP_FUSE_REFRESH=1 -DHDGROUP_NATIVE_OUTPUT=1 -DHDGROUP_TOEPLITZ=1 \
  -I. -Isource -Ishared -Iconfirmrun -c gf37.cpp tune/*.S check/pipe.S confirmrun/lanes.S
ar rcs libgf37.a gf37.o gen_p3.o outer_*.o pipe.o lanes.o
sha256sum base.inc libgf37.a
