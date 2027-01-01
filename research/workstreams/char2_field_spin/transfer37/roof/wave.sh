#!/bin/bash
source guard.sh > wave.info
export A=$PWD SRC=$PWD/../source
python3 -B generate.py > generates.txt
cat generates.txt
for src in linear.S wave??.S;do
    x=measure-${src%.S}
    g++-15 -O3 -march=znver4 leaf.cpp "$src" mix.S cache.S -o leaf
    g++-15 -O3 -Wl,--gc-sections base.o "$src" mix.S burst.S -o wide
    sha256sum "$src" wide leaf > "$x.sha256"
    ./leaf > "$x.csv"
    while read -r args; do echo "args $args"; ./wide $args; done < wave.in > "$x.log"
    python3 -B - "$x" <<'PY'
from statistics import median
from verify import verify
import csv,sys
x=sys.argv[1]
timing=verify(x,'wave')
print(x,'cycles',median(int(r[1])/32768 for r in csv.reader(open(x+'.csv')) if r[0]=='1'),
    'hot outer',timing[13,1,'O',4,8][1],'K20',timing[20,1,'T',2,8][0])
PY
done
