#!/bin/bash
source guard.sh > test.info
export A=$PWD SRC=$PWD/../source
sed -e 's|prefix.S mix.S scan.S|-c|' -e 's|-o "\$1"|-o base.o|' build-current.sh > object.sh
bash object.sh wide
run(){
    name=$1
    shift
    python3 -B hints.py "$@"
    g++-15 -O3 -Wl,--gc-sections base.o varp.S mix.S vars.S -o wide
    sha256sum wide varp.S vars.S > "$name.sha256"
    while read -r args; do echo "args $args"; ./wide $args; done < test.in > "$name.log"
    echo "$name"
    python3 -B - "$name.log" <<'PY'
import sys,collections,statistics
d=collections.defaultdict(list)
for line in open(sys.argv[1]):
 a=line.split(',')
 if a[0]=='time' and a[1]=='1048576':d[a[3]+a[7]].append(int(a[10])/1048576)
print({k:round(statistics.median(v),3) for k,v in d.items()})
PY
}
run burst 16 0 0 1
run pf1 16 1024 0 1
run pf2 16 2048 0 1
run pf4 16 4096 0 1
run pf8 16 8192 1 1
run pf16 16 16384 1 1
