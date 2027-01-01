#!/bin/bash
# Workspace replay on an idle Ryzen 7950X with GCC 15 and user PMU access.
set -euo pipefail
umask 077
a=$(realpath "$(dirname "$0")")
test "$(df -B1 --output=avail /tmp|tail -1)" -gt 21600000000
root=$(mktemp -d /tmp/outer37.XXXXXXXX)
echo "Preserve verified results off-host before clearing $root"
mkdir "$root"/{source,shared,pressure,epoch,screen,stride,issue,lead,tune}
git archive f0656bf4b8807ee942fb04fe41d064578b642fe6 spin/experiments/char2_field_spin | tar -xf - --strip-components=3 -C "$root/source"
(cd "$root/source"; sha256sum *.cpp *.h) > "$root/sources.sha256"
cp "$a"/../../{build.sh,split.h} "$a"/../{guard.sh,counters.h,table.h,scan.S,prefix.S,mix.S,train.py,hints.py,schedule.py,census.py} "$root/shared/"
cp "$a"/../pressure/{generate.py,combine.in,bench.cpp,run.sh,verify.py} "$root/pressure/"
cp "$a"/../epoch/{epoch.py,balance.py,front.py} "$root/epoch/"
for phase in screen stride issue lead tune; do
    cd "$root/$phase"
    cp "$a"/{design.py,schedule_outer.py,model.py,outer.h,build.sh,*.in} .
    timeout 120 bash build.sh "$phase"
    timeout 190 bash run.sh "$phase"
    python3 -B verify.py "$phase" > summary.txt
    tail -1 summary.txt
done
perf list --details | grep -E -A4 '^  (ls_.*fills|de_dis_dispatch_token_stalls|ls_alloc_mab|ls_st_commit_cancel2|l2_pf_miss)' > events.txt
for s in hold fresh cached; do
    timeout 230 bash run.sh "$s"
    python3 -B verify.py "$s" > "$s.txt"
done
python3 -B verify.py tune hold fresh cached > all.txt
cd "$root"
python3 -B "$a/report.py" > result.txt
head -1 result.txt
