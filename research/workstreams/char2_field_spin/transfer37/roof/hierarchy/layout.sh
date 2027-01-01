#!/bin/bash
source ../shared/guard.sh > layout.info
export A=$PWD SRC=$PWD/../source
sed -e 's/replay.cpp/layout.cpp/' -e 's/count\*.S -o "$1"/-o layout/' flags.sh > layout-flags.sh
bash layout-flags.sh wide
sha256sum layout > layout.sha256
timeout 130 ./layout > layout.log
tail -1 layout.log
wc -l layout.log
