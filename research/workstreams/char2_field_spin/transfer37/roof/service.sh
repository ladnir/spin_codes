#!/bin/bash
source guard.sh > service.info
python3 -B replay.py > mix-count.txt
g++-15 -O3 micro.cpp micro.S -o replay
g++-15 -O3 -march=znver4 stream.cpp -o stream
sha256sum stream replay micro.S micro.h > service.sha256
./replay > mix.csv
./stream > stream.csv
python3 -B - <<'PY'
import statistics,collections,csv
d=collections.defaultdict(list)
for name,r,n,i,ns,c,a,b in csv.reader(open('mix.csv')):
    d[name].append(int(c)/int(i))
for k,v in d.items():print(k,statistics.median(v))
print(list(map(statistics.median,zip(*[list(map(int,r)) for r in csv.reader(open('stream.csv'))]))))
PY
