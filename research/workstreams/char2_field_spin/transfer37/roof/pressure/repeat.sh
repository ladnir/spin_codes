#!/bin/bash
# From the repo root on a quiet Zen 4 Linux host. Run suites serially.
set -euo pipefail
umask 077
a=$(realpath "$(dirname "$0")")
test "$(df -B1 --output=avail /tmp|tail -1)" -gt 21550000000
root=$(mktemp -d /tmp/low37.XXXXXXXX)
echo "Preserve verified results off-host before clearing $root"
mkdir "$root"/{source,shared,trial,tune,window}
git archive f0656bf4b8807ee942fb04fe41d064578b642fe6 spin/experiments/char2_field_spin | tar -xf - --strip-components=3 -C "$root/source"
(cd "$root/source"; sha256sum *.cpp *.h) > "$root/sources.sha256"
cp "$a"/../../{build.sh,split.h} "$a"/../{guard.sh,counters.h,table.h,scan.S,prefix.S,mix.S,train.py,hints.py,schedule.py,census.py} "$root/shared/"
for phase in trial tune window; do
    cp "$a"/{*.py,*.cpp,*.sh} "$root/$phase/"
done
cp "$a/screen.in" "$root/trial/"
cp "$a"/{combine,tune,hold,cached}.in "$root/tune/"
cp "$a"/{combine,window,window_hold}.in "$root/window/"
cd "$root/trial"
timeout 120 bash build.sh
timeout 180 bash run.sh screen
python3 -B verify.py screen > data.txt
cd "$root/tune"
timeout 120 bash build.sh
timeout 180 bash run.sh tune
timeout 260 bash run.sh hold
timeout 140 bash cached.sh
python3 -B verify.py tune hold cached > all.txt
cd "$root/window"
timeout 120 bash window.sh
timeout 150 bash run.sh window
timeout 160 bash run.sh window_hold
python3 -B verify.py window window_hold > results.txt
tail -n1 ../trial/data.txt ../tune/all.txt results.txt
