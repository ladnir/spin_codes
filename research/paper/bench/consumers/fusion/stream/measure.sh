set -euo pipefail
test "$(cat audit.exit)" = 0
. ../locks
test "$(cat /sys/devices/system/cpu/cpufreq/boost)" = 0
mkdir timings
for p in 1 2 3;do
 case $p in 1) order='old 16 24';;2) order='16 24 old';;3) order='24 old 16';;esac
 for k in 1048576 1048704 524288 786432 1310720 2097152;do
  n=31
  if test "$k" = 1048576;then n=81;fi
  for cpu in 7 15;do
   for tile in $order;do
    opt=;bin=./stream
    if test "$tile" = old;then bin=../fast;else opt="-tile $tile";fi
    if test "$cpu" = 15;then opt="$opt -streamScratch";fi
    f=timings/$k-$cpu-$tile-$p.jsonl
    taskset -c 15 $bin -paired -nt -k $k -rx $cpu -trials $n $opt >$f 2>&1
    grep -q '"all_batches_verified":true' $f
   done
  done
  echo $p $k $(date -u)
 done
done
