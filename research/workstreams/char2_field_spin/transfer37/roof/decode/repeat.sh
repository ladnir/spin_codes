#!/bin/bash
# Run serially on Peach with REPO pointing at the pinned clone.
set -euo pipefail
umask 077
a=$(realpath "$(dirname "$0")")
test "$(df -B1 --output=avail /tmp|tail -1)" -gt 21600000000
echo "77756d137c00b846d3ac1ce6dd5efc44d4330e7fe491d4844cab818f755f7404  $1" | sha256sum -c -
echo "8ef81bba8f5883c7e39575b9c710a6595e10f68a0ecf530bc97ba357b0e79a7c  $2" | sha256sum -c -
joint=$(realpath "$1")
outer=$(realpath "$2")
root=$(mktemp -d /tmp/decode37.XXXXXXXX)
echo "Verify and preserve results off-host before clearing $root"
mkdir "$root/source"
git -C "$REPO" archive f0656bf4b8807ee942fb04fe41d064578b642fe6 spin/experiments/char2_field_spin | tar -xf - --strip-components=3 -C "$root/source"
cd "$root"
tar -xzf "$joint" sources.sha256 final/gen_j3.S final/flags.sh final/outer.h final/map.inc final/bench.cpp final/gen_p3.S final/outer_mix_input1_1_128.S final/outer_mix_nt_1_128.S final/verify.py final/census.py final/model.py
tar -xzf "$outer" shared/guard.sh shared/counters.h shared/split.h shared/table.h
sha256sum final/* shared/* > inherited.sha256
for s in scalar isolate width vector carry pack timing confirm;do
    mkdir "$s"
    cp "$a"/{emit.py,plans.py,audit.py,build.sh,run.sh,"$s.in"} "$s/"
    (cd "$s"; timeout 135 bash build.sh "$s"; timeout 240 bash run.sh "$s")
done
cp "$a"/{planes.in,repeat.in,stability.in} confirm/
(cd confirm; timeout 240 bash run.sh planes)
(cd confirm; timeout 240 bash run.sh repeat)
(cd confirm; timeout 210 bash run.sh stability)
(cd confirm; python3 -B "$a/pressure.py" > pressure.txt)
python3 -B "$a/report.py" > results.txt
cat results.txt
