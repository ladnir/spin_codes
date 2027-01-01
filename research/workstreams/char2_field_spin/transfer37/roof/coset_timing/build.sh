#!/bin/bash
set -euo pipefail
cp ../test/{run.sh,audit.py,wrap.h,bench.cpp} .
bash ../test/build.sh "$1" > build.log
python3 -B slots.py > slots.txt
head -4 static.txt
tail -1 slots.txt
