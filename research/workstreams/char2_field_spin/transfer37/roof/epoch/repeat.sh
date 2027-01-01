#!/bin/bash
# From the repository root, on one idle Zen 4 Linux host.
set -euo pipefail
umask 077
a=$(realpath "$(dirname "$0")")
test "$(df -B1 --output=avail /tmp|tail -1)" -gt 21600000000
root=$(mktemp -d /tmp/epoch37.XXXXXXXX)
echo "Preserve verified results off-host before clearing $root"
mkdir "$root"/{source,shared,pressure,screen,balance,front,tune}
git archive f0656bf4b8807ee942fb04fe41d064578b642fe6 spin/experiments/char2_field_spin | tar -xf - --strip-components=3 -C "$root/source"
(cd "$root/source"; sha256sum *.cpp *.h) > "$root/sources.sha256"
cp "$a"/../../{build.sh,split.h} "$a"/../{guard.sh,counters.h,table.h,scan.S,prefix.S,mix.S,train.py,hints.py,schedule.py,census.py} "$root/shared/"
cp "$a"/../pressure/{generate.py,combine.in,bench.cpp,run.sh,cached.sh,verify.py} "$root/pressure/"
for phase in screen balance front tune; do
    cd "$root/$phase"
    cp "$a"/{*.py,*.in,build.sh} .
    script=$phase
    if [[ "$phase" == screen ]]; then script=epoch; fi
    timeout 120 bash build.sh "$script"
    timeout 190 bash run.sh "$phase"
    python3 -B verify.py "$phase" > summary.txt
    tail -1 summary.txt
    if [[ "$phase" == balance ]]; then
        timeout 130 bash run.sh diagnose
        python3 -B verify.py diagnose > diag.txt
        tail -1 diag.txt
    fi
done
perf list --details | grep -A4 -E '^  (de_dis_dispatch_token_stalls|ls_alloc_mab|ls_st_commit_cancel2|ls_.*fills|ls_dispatch)' > events.txt
timeout 210 bash run.sh hold
timeout 150 bash cached.sh
cp "$a/cachehold.sh" .
timeout 150 bash cachehold.sh
python3 -B verify.py tune hold cached cachehold > all.txt
tail -1 all.txt
cd "$root"
python3 -B "$a/report.py" > result.txt
