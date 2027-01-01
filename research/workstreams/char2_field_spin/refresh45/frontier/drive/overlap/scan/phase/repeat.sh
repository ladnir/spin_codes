set -euo pipefail
export TMPDIR=$PWD
source guard.sh >repeat.host
sha256sum --quiet -c c1/build
python3 -B tune.py release keep_perm_w4_s15 |cmp - phase.S
python3 -B spread.py release 0_20_3_2_0_8 |cmp - spread.S
for m in repeat new;do
    seeds="577 271 113"
    if test "$m" = new;then seeds="3571 5011 6211";fi
    timeout 150 ./compare $seeds >"$m.log"
    python3 -B confirm.py "$m.log" |tee "$m.stats"
done
