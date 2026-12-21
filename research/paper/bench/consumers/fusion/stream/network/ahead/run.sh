#!/bin/bash
# Run in a fresh leadtest/ alongside completed epoch/ and network/ directories.
set -euo pipefail
test ! -e bench
python3 build.py >build.log
bash measure.sh audit
bash measure.sh pilot
echo "$?" >test.exit
bash measure.sh extra
python3 outer.py >outerbuild.log
tail -1 outerbuild.log >outerlink.log
bash measure.sh hashcheck
bash measure.sh hashgrid
python3 prefetch.py >pfbuild.log
bash measure.sh pfcheck
bash measure.sh pfgrid
echo "$?" >pfjob.exit
bash measure.sh confirm
python3 stats.py confirm
