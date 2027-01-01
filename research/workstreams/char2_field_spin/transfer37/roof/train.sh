#!/bin/bash
source guard.sh > train.info
export A=$PWD SRC=$PWD/../source
sed -e 's|prefix.S mix.S scan.S|-c|' -e 's|-o "\$1"|-o base.o|' build-current.sh > object.sh
bash object.sh wide
run(){
    name=$1
    shift
    python3 -B train.py "$@"
    g++-15 -O3 -Wl,--gc-sections base.o varp.S mix.S vars.S -o wide
    sha256sum wide varp.S vars.S > "$name.sha256"
    while read -r args; do echo "args $args"; ./wide $args; done < train.in > "$name.log"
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
run linear 0 0 0 1
run front 0 0 1 1
run front2 0 0 2 1
run front1 1 0 1 0
run next 1 8192 1 1
run next2 1 16384 1 1
run next3 1 24576 1 1
run next4 1 32768 1 1
