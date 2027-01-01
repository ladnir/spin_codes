#!/bin/bash
source guard.sh > leaf.info
g++-15 -O3 -march=znver4 leaf.cpp linear.S mix.S cache.S -o leaf
sha256sum leaf > leaf.sha256
./leaf > leaf.csv
python3 -B - <<'PY'
from statistics import median
import csv,collections
data=collections.defaultdict(list)
for k,c,a,b,d in csv.reader(open('leaf.csv')):data[k].append(int(c)/4096/(8 if k in '01' else 16))
for k,v in data.items():print(k,min(v),median(v),max(v))
PY
