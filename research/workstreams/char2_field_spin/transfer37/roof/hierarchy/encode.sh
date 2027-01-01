#!/bin/bash
set -euo pipefail
cp sweep.in planes.in ../tune/
cd ../tune
(
 source ../shared/guard.sh > rebuild.info
 export A=$PWD SRC=$PWD/../source
 timeout 120 bash flags.sh wide
 sha256sum -c --quiet build.sha256
 objdump -d -Mintel --no-show-raw-insn wide | sha256sum > check.sha256
 diff -u <(cut -c1-64 disassembly.sha256) <(cut -c1-64 check.sha256)
)
timeout 240 bash run.sh sweep
python3 -B verify.py sweep > sweep.txt
tail -1 sweep.txt
timeout 200 bash run.sh planes
python3 -B verify.py sweep planes > actual.txt
tail -1 actual.txt
