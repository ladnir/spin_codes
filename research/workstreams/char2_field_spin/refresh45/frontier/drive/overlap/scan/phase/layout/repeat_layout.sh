set -euo pipefail
export TMPDIR=$PWD
source guard.sh >repeat.host
sha256sum --quiet -c c1/build
for m in repeat new; do
    seeds="577 271 113"
    if test "$m" = new; then seeds="7103 8111 9257 10007 12101"; fi
    timeout 180 ./compare $seeds >"$m.log"
    python3 -B confirm.py "$m.log"|tee "$m.stats"
done
