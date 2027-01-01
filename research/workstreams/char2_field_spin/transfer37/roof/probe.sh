#!/bin/bash
source guard.sh >probe.info
python3 -B micro.py
g++-15 -O3 micro.cpp micro.S -o probe
./probe > probe.csv
sha256sum probe micro.S micro.h > probe.sha256
python3 -B - <<'PY'
import csv,statistics,collections
m=collections.defaultdict(list)
for key,r,n,i,ns,c,a,b in csv.reader(open('probe.csv')):
    m[key].append(int(c)/(int(n)*int(i)))
for k,v in m.items(): print(k,round(statistics.median(v),4))
PY
