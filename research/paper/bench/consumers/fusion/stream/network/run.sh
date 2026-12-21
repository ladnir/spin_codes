#!/bin/bash
# Run from a new network/ sibling of the completed epoch/ benchmark tree.
set -euo pipefail
test ! -e bench
python3 build.py >build2.log 2>&1
echo "$?" >build2.exit
bash measure.sh audit >sweep.log 2>&1
bash measure.sh grid >>sweep.log 2>&1
echo "$?" >sweep.exit
bash measure.sh confirm >confirmjob.log 2>&1
echo "$?" >confirmjob.exit
bash measure.sh crosscheck >verifyjob.log 2>&1
echo "$?" >verifyjob.exit
python3 stats.py confirm
