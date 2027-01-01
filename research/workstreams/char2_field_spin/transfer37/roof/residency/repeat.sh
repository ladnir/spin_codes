#!/bin/bash
# REPO names a clone with the pinned commit. Arguments are the joint and outer records.
set -euo pipefail
umask 077
a=$(realpath "$(dirname "$0")")
test "$(df -B1 --output=avail /tmp|tail -1)" -gt 21600000000
echo "77756d137c00b846d3ac1ce6dd5efc44d4330e7fe491d4844cab818f755f7404  $1" | sha256sum -c -
echo "8ef81bba8f5883c7e39575b9c710a6595e10f68a0ecf530bc97ba357b0e79a7c  $2" | sha256sum -c -
joint=$(realpath "$1")
outer=$(realpath "$2")
root=$(mktemp -d /tmp/res37.XXXXXXXX)
echo "Verify and preserve results off-host before clearing $root"
mkdir "$root"/{source,test}
git -C "$REPO" archive f0656bf4b8807ee942fb04fe41d064578b642fe6 spin/experiments/char2_field_spin | tar -xf - --strip-components=3 -C "$root/source"
cd "$root"
tar -xzf "$joint" sources.sha256 final/{gen_j3.S,flags.sh,outer.h,map.inc,bench.cpp,gen_p3.S,outer_mix_input1_1_128.S,outer_mix_nt_1_128.S}
tar -xzf "$outer" shared/{guard.sh,counters.h,split.h,table.h}
sha256sum final/* shared/* > inherited.sha256
cp "$a"/{*.in,*.py,*.cpp,*.sh} test/
cd test
timeout 120 bash build.sh
timeout 240 bash run.sh main
timeout 210 bash steady.sh
timeout 240 bash after.sh
timeout 280 bash window.sh
python3 -B report.py main > result.txt
python3 -B steady_report.py > steady.txt
python3 -B report.py after > after.txt
python3 -B report.py window > window.txt
grep ^delta result.txt after.txt
