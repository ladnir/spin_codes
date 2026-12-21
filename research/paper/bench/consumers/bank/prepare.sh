#!/usr/bin/env bash
# Use an empty work directory on the benchmark host.
set -euo pipefail
if [[ $# != 3 ]]; then
    echo "usage: $0 SPIN_SOURCE LIBSPIN_A SPIN_REVERSE_SPLIT_S" >&2
    exit 2
fi
here=$(cd "$(dirname "$0")" && pwd)
flags=(-O3 -std=c++20 -march=znver4 "-I$1/include" "-I$1/src")
wrap=-Wl,--wrap=spin_reverse_split,--wrap=_ZNK4spin15PreparedEncoder23transpose_inplace_bytesESt4spanISt4byteLm18446744073709551615EERNS0_9WorkspaceE
python3 "$here/generate_regions.py" "$3" policy.S
gcc -c policy.S -o policy.o
for n in 0 36; do
    g++ "${flags[@]}" -DBANK_CACHED_REGIONS=$n -DBANK_TEST "$here/region_policy.cpp" policy.o "$2" "$wrap" -o check$n
    g++ "${flags[@]}" -DBANK_CACHED_REGIONS=$n -c "$here/region_policy.cpp" -o policy$n.o
done
g++ "${flags[@]}" -DREPLAY "$here/factors.cpp" "$2" -Wl,--wrap=spin_reverse_split,--wrap=spin_transpose_outer -o factors
printf '%s\n' "$wrap" >wrap.flags
for lock in prindal-rs8-campaign prindal-addition-encoder-benchmark bare-spin-benchmark hypercat-benchmark hypercat-global-benchmark;do
 exec {fd}>"/tmp/$lock.lock"
 flock -n "$fd"
done
export RAYON_NUM_THREADS=1 FLOCK_VERIFY_THREADS=1 FLOCK_ALLCORE=0

for n in 0 36; do taskset -c 15 ./check$n; done
mkdir factorsout changes
for p in 1 2 3;do
 order='0 1 2 3 4 5 6 7 8'
 if test $p = 2;then order='8 7 6 5 4 3 2 1 0';fi
 for rd in 0 1;do
 for m in $order;do
 taskset -c 15 ./factors $m $rd >factorsout/r-$rd-$m-$p.txt
 done
 done
 echo pass=$p
done
for m in 1 2 4 5; do taskset -c 15 ./factors $m 0 inspect >changes/$m.txt;done
