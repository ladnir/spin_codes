#!/bin/bash
source ../shared/guard.sh > pair.info
export A=$PWD SRC=$PWD/../source
python3 -B paired.py
sed -e 's/replay.cpp/pair.cpp/' -e 's/count\*.S -o "$1"/pair.S -o pair/' flags.sh > pair-flags.sh
bash pair-flags.sh wide
sha256sum pair pair.S pair.h > pair.sha256
timeout 150 ./pair > pair.log
tail -1 pair.log
wc -l pair.log
