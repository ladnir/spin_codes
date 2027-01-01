set -euo pipefail
export TMPDIR=$PWD
source guard.sh >repeat.host
sha256sum --quiet -c "$1/build"
for f in repeat unseen;do
    seeds="577 271 113"
    if test "$f" = unseen;then seeds="24001 25307 26627 27851 29123";fi
    timeout 180 ./compare $seeds >"$f.log"
    python3 -B confirm.py "$f.log" |tee "$f.stats"
done
