set -euo pipefail
test "$(cat pcheck.exit)" = 0
. ../locks
test "$(cat /sys/devices/system/cpu/cpufreq/boost)" = 0
mkdir confirm
ulimit -c 0
for p in 1 2 3;do
 case $p in 1) order="old single chunks";;2) order="single chunks old";;3) order="chunks old single";;esac
 for k in 1048576 1048704 524288 2097152;do
  for mode in $order;do
   opt=
   case $mode in single) opt="-tile 24";; chunks) opt="-tile 24 -chunk 24";;esac
   f=confirm/$k-$mode-$p.log
   timeout 40 taskset -c 15 ./piped -nt -paired -rx 7 -wall -trials 61 -k $k $opt >$f 2>&1
   grep -q '^verified' $f
   echo $p $k $mode $(grep ^wall $f|sort -nk2|sed -n 31p)
  done
 done
done
