#!/bin/bash
# From the repository root, run bash research/workstreams/char2_field_spin/transfer37/roof/repeat.sh
set -euo pipefail
umask 077
a=$(realpath "$(dirname "$0")")
rev=f0656bf4b8807ee942fb04fe41d064578b642fe6
test "$(df -B1 --output=avail /tmp|tail -1)" -gt 21550000000
root=$(mktemp -d /tmp/roof37.XXXXXXXX)
echo "Preserve and verify logs and sources before removing $root"
mkdir "$root"/{first,control,source,orig}
cp "$a"/{*.S,*.py,*.h,*.cpp,*.in,*.sh,predictions.txt} "$root/first/"
cp "$a"/../{build.sh,run.sh,bench.cpp,split.h} "$a"/../peach/{trial.h,schedule.h} "$root/orig/"
git archive "$rev" spin/experiments/char2_field_spin | tar -xf - --strip-components=3 -C "$root/source"
cd "$root"
(cd source; sha256sum *.cpp *.h) > sources.sha256
(cd control; SRC="$root/source" A="$root/orig" bash ../orig/build.sh wide
objdump -dC -Mintel --no-show-raw-insn wide > stock.txt)
cd first
timeout 60 bash probe.sh
timeout 90 bash build.sh 1
timeout 300 bash run.sh pilot
timeout 150 bash test.sh
timeout 160 bash train.sh
timeout 180 bash tune.sh
timeout 90 bash final.sh
timeout 300 bash run.sh roof
sha256sum predictions.txt >forecast.sha256
timeout 250 bash run.sh hold
timeout 60 bash service.sh
timeout 60 bash leaf.sh
timeout 120 bash wave.sh | tee wave.txt
python3 -B frontier.py > witness.txt
python3 -B abstract.py > abstract.txt
python3 -B census.py ../control/stock.txt > census.txt
python3 -B model.py ../control/stock.txt last.txt > model.txt
python3 -B verify.py > results.txt
tail -1 results.txt
