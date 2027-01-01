#!/bin/bash
# Peach, with REPO pointing to the pinned Git clone.
set -euo pipefail
umask 077
a=$(realpath "$(dirname "$0")")
test "$(df -B1 --output=avail /tmp|tail -1)" -gt 21600000000
echo "77756d137c00b846d3ac1ce6dd5efc44d4330e7fe491d4844cab818f755f7404  $1" | sha256sum -c -
echo "8ef81bba8f5883c7e39575b9c710a6595e10f68a0ecf530bc97ba357b0e79a7c  $2" | sha256sum -c -
echo "af4d239bff83b0c747a20d545efc5aabe1c24ccd4026b94b05df67aad54626b1  $3" | sha256sum -c -
echo "b7562f5fe534f06469f6fd617902df3c1b04bfdde9dcd044133ed17264a1e70e  $4" | sha256sum -c -
cosets=$(realpath "$4")
joint=$(realpath "$1")
outer=$(realpath "$2")
decode=$(realpath "$3")
root=$(mktemp -d /tmp/spacing37.XXXXXXXX)
echo "Verify and preserve results off-host before clearing $root"
mkdir "$root/source"
git -C "$REPO" archive f0656bf4b8807ee942fb04fe41d064578b642fe6 spin/experiments/char2_field_spin | tar -xf - --strip-components=3 -C "$root/source"
cd "$root"
tar -xzf "$joint" sources.sha256 final/flags.sh final/outer.h final/gen_p3.S final/outer_mix_input1_1_128.S final/outer_mix_nt_1_128.S final/census.py
tar -xzf "$outer" shared/guard.sh shared/counters.h shared/split.h shared/table.h
tar -xzf "$decode" confirm/gen_j1.S confirm/map.inc
tar -xzf "$cosets" check/pipe.S check/bench.cpp check/wrap.h check/run.sh check/verify.py check/decl.h
sha256sum final/* shared/* confirm/* check/* > inherited.sha256
for phase in width spread carry joint halves rotate refine confirmrun local validate;do
    mkdir "$phase"
    cp "$a"/{build.sh,emit.py,audit.py} "$phase/"
    (cd "$phase"; timeout 135 bash build.sh "$phase")
    suites="$phase"
    if [ "$phase" = confirmrun ];then
        suites="check standalone fresh repeat"
    elif [ "$phase" = validate ];then
        suites="verify2 time2 planes2"
    fi
    for s in $suites;do
        cp "$a/$s.in" "$phase/"
        (cd "$phase"; timeout 240 bash run.sh "$s")
    done
done
python3 -B "$a/report.py" > results.txt
cat results.txt
