#!/usr/bin/env bash
set -euo pipefail
ulimit -c 0
cd "$(dirname "$0")"
. ./locks
test "$(cat /sys/devices/system/cpu/cpufreq/boost)" = 0
test "$(cat /sys/devices/system/cpu/cpu15/cpufreq/scaling_max_freq)" = 4500000
{ date -u; lscpu; uname -a; c++ --version; cat /sys/devices/system/cpu/cpu15/cpufreq/{scaling_governor,scaling_max_freq}; cat /sys/devices/system/cpu/cpufreq/boost; } >machine.txt
sha256sum bin/* compare.cpp link.py measure.sh old.tgz oldspin.tgz ct.tgz spin.tgz >bin.sha256
if [[ ${1:-} == check ]]; then
 for noise in regular stationary; do
  for exe in current old;do
   for code in ba8 ba32 rm spin;do
    echo "$exe $noise $code"
    timeout 15 taskset -c 15 "bin/$exe" "$code" "$noise" 18 1 >"check-$exe-$noise-$code.csv"
    tail -1 "check-$exe-$noise-$code.csv"
   done
  done
 done
 exit 0
fi
mkdir runs
# Sample other high-CPU processes, and wait for a quiet period.
busy() {
 top -bn2 -d1 -w 250 | awk '/^top -/{f++} f==2 && $1~/^[0-9]+$/ && $9+0>25 && $12!~/^(top|kworker|old|current)/ {print $12,$9}'
}
for ((i=0;i<10;++i));do if [[ -n $(busy) ]];then i=0;fi;done
: >runs/noise
(while true;do busy >>runs/noise;done)&
monitor=$!
trap 'kill "$monitor" 2>/dev/null || true' EXIT
for pass in 1 2 3;do
 for e in 18 20;do
  for noise in regular stationary;do
   case $pass in
    1) codes=(ba8 ba32 rm spin); builds=(old current);;
    2) codes=(spin rm ba32 ba8); builds=(current old);;
    3) codes=(rm ba8 spin ba32); builds=(old current);;
   esac
   for code in "${codes[@]}";do
    for exe in "${builds[@]}";do
     name=$exe-$noise-$code-$e-$pass
     echo "$(date -u) $name"
     timeout 35 taskset -c 15 "bin/$exe" "$code" "$noise" "$e" 21 >runs/"$name".csv 2>runs/"$name".log
     grep -qx 'verified 26 batches' runs/"$name".log
    done
   done
  done
 done
done
kill "$monitor" || true
wait "$monitor" || true
trap - EXIT
sleep 2
sha256sum --quiet -c bin.sha256
wc -l runs/noise
echo COMPLETE
