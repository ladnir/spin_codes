set -euo pipefail
export TMPDIR=$PWD
source guard.sh >repeat.host
sha256sum --quiet -c "$1/build"
for f in repeat unseen;do
    seeds="577 271 113"
    if test "$f" = unseen;then seeds="19441 20327 21517 22159 23251";fi
    timeout 180 ./compare $seeds >"$f.log"
    python3 -B confirm.py "$f.log" |tee "$f.stats"
done
