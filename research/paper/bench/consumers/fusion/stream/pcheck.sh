set -euo pipefail
test "$(cat concurrent.exit)" = 0
python3 pipeline.py
sed "s|root/'stream'|root/'piped'|" build.py >compile_pipe.py
python3 compile_pipe.py >pipebuild.log 2>&1
. ../locks
mkdir pipeline
ulimit -c 0
for k in 1048576 1048704 524288 2097152;do
 for b in 24 77;do
  f=pipeline/check-$k-$b
  timeout 20 taskset -c 15 ./piped -paired -nt -k $k -rx 7 -trials 3 -audit -tile 24 -chunk $b >$f.log 2>&1
  grep '^audit ' $f.log >$f.txt
  cmp checks/$k-ref.txt $f.txt
 done
 echo matched $k
done
for b in 0 24 48 96;do
 opt=
 if test $b != 0;then opt="-tile 24 -chunk $b";fi
 f=pipeline/pilot-$b.log
 timeout 25 taskset -c 15 ./piped -nt -paired -wall -rx 7 -trials 31 -k 1048576 $opt >$f 2>&1
 grep -q '^verified' $f
 grep '^wall ' $f|sort -nk2|sed -n 16p
done
