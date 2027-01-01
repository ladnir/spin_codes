#!/bin/bash
# Start at the git root. Use only on an idle Zen 4 host with CPU 2 available.
set -euo pipefail
umask 077
a=$(realpath "$(dirname "$0")")
test "$(df -B1 --output=avail /tmp|tail -1)" -gt 21550000000
root=$(mktemp -d /tmp/coset37.XXXXXXXX)
echo "Preserve logs off-host before clearing $root"
mkdir "$root"/{source,test,shared}
mkdir "$root/shared/peach"
git archive f0656bf4b8807ee942fb04fe41d064578b642fe6 spin/experiments/char2_field_spin | tar -xf - --strip-components=3 -C "$root/source"
(cd "$root/source"; sha256sum *.cpp *.h) > "$root/sources.sha256"
cp "$a"/../../{build.sh,split.h} "$a"/../{guard.sh,counters.h,table.h,scan.S,prefix.S,mix.S,train.py,hints.py} "$root/shared/"
cp "$a"/../../peach/schedule.h "$root/shared/peach/"
cp "$a"/{*.sh,*.py,*.cpp,*.in} "$root/test/"
cd "$root/test"
timeout 100 bash build.sh
timeout 180 bash run.sh screen
timeout 260 bash run.sh confirm
timeout 180 bash access.sh
timeout 100 bash capacity.sh
python3 -B verify.py screen confirm orig rev4 rev16 rev64 pf_1_2_0 pf_2_2_1 pf_3_2_1 pf_4_1_1 pf_2_1_n pf_2_4_1 capacity | tee results.txt
