set -euo pipefail
. ../locks
ulimit -c 0
mkdir -p checks
for k in 1048576 1048704 524288 524416 786432 1310720 2097152;do
 for tile in ref 24 1 17 32;do
    opt="-tile $tile"
    if test "$tile" = ref;then opt=-reference;fi
    if test "$tile" = 17;then opt="$opt -streamScratch";fi
    f=checks/$k-$tile
    taskset -c 15 ./stream -paired -nt -k $k -rx 7 -trials 3 -audit $opt >$f.log 2>&1
    grep -q '"all_batches_verified":true' $f.log
    grep '^audit ' $f.log >$f.txt
    test "$(wc -l <$f.txt)" = 8
    cmp checks/$k-ref.txt $f.txt
    echo matched $k $tile
 done
done
