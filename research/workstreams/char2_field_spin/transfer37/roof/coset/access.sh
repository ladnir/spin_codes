#!/bin/bash
source ../shared/guard.sh > access.info
export A=$PWD SRC=$PWD/../source
sed -e 's|bench.cpp|access.cpp|' -e 's|-o "\$1"|-o access|' flags.sh > access-build.sh
for name in orig rev4 rev16 rev64 pf_1_2_0 pf_2_2_1 pf_3_2_1 pf_4_1_1 pf_2_1_n pf_2_4_1;do
    python3 -B access.py "$name"
    bash access-build.sh wide
    sha256sum access.cpp access > "$name.sha256"
    while read -r args; do echo "args $args"; ./access $args; done < access.in > "$name.log"
    python3 -B - "$name" <<'PY'
from statistics import median
import sys
rows=[s.split(',') for s in open(sys.argv[1]+'.log') if s.startswith('time,')]
print(sys.argv[1],*[round(median(int(r[8])/1e6 for r in rows if r[3]==v and r[6]=='2'),4) for v in '04'])
PY
done
