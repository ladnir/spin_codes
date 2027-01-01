#!/bin/bash
source guard.sh > tune.info
seeds=$(seq 0 17)
python3 -B schedule.py $seeds | tee tune.txt
for n in hand $seeds;do
    if [[ "$n" == hand ]];then s=seed.S;else s=s$n.S;fi
    g++-15 -O3 -Wl,--gc-sections base.o varp.S mix.S "$s" -o wide
    sha256sum wide varp.S "$s" > "$n.sha256"
    while read -r args; do echo "args $args"; ./wide $args; done < tune.in > "$n.log"
done
