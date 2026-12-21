set -euo pipefail
test "$(cat timed.exit)" = 0
python3 wall.py
sed "s/list(ex.map(compile,names))/compile('SpinOtBench')/; s|root/'stream'|root/'paired'|" build.py >compile_wall.py
python3 compile_wall.py >wallbuild.log 2>&1
. ../locks
mkdir wall
ulimit -c 0
for p in 1 2 3;do
 case $p in 1) order="old 24";;2) order="24 old";;3) order="old 24";;esac
 for k in 1048576 1048704 524288 2097152;do
  for mode in $order;do
   opt=
   if test "$mode" = 24;then opt="-tile 24";fi
   f=wall/$k-$mode-$p.log
   timeout 45 taskset -c 15 ./paired -nt -paired -rx 7 -wall -trials 41 -k $k $opt >$f 2>&1
   grep -q '^verified' $f
   echo $p $k $mode $(date -u)
  done
 done
done
