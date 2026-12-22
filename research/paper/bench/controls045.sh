#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
while [[ ! -f measure045.exit ]];do sleep 3;done
test "$(cat measure045.exit)" = 0
. ./locks
test "$(cat /sys/devices/system/cpu/cpufreq/boost)" = 0
test "$(cat /sys/devices/system/cpu/cpu15/cpufreq/scaling_max_freq)" = 4500000
PCS=$PWD/bin/spin_pipeline
mkdir -p controls
 : >controls/noise
 (while true;do top -bn2 -d1 -w 250 | awk '/^top -/{f++} f==2 && $1 ~ /^[0-9]+$/ && $9+0>25 && $12 !~ /^(spin_pipeline|hypercat-floc|top|kworker)/ {print $12, $9}' >>controls/noise; done) &
 monitor=$!
 trap 'kill "$monitor" 2>/dev/null || true' EXIT

for pass in 1 2; do
 shapes=(square rect)
 policies=(streaming cached fresh)
 if [[ $pass == 2 ]];then shapes=(rect square);policies=(fresh cached streaming);fi
 for C in "${shapes[@]}";do
  for policy in "${policies[@]}";do
   echo "pass=$pass case=$C policy=$policy $(date -u)"
   taskset -c 15 "$PCS" --case "$C" --profile turbo --lanes 1 --method baseline --operation pcs-profile --fold-schedule 12 --gather-schedule 6 --hash-schedule 5 --huge-pages 1 --output-stores "$policy" --iterations 1 --samples 7 >"controls/$C-1-$policy-$pass.log" 2>&1
  done
 done
done
kill "$monitor" 2>/dev/null||true
wait "$monitor"||true
trap - EXIT
test ! -s controls/noise
echo CONTROLS_DONE
