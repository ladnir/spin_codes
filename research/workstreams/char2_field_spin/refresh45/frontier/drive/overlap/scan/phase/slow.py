from collections import defaultdict
from statistics import median
import sys
for f in sys.argv[1:]:
    m=defaultdict(list)
    for l in open(f):
        a=l.split()
        if a[0]=='pmc':
            if a[3]=='0':p=float(a[5])
            else:q=list(map(float,a[5::2]));names=a[6::2]
        if a[0]=='time' and a[1]!='ref':
            m[q[0]>9.5].append([float(a[4]),p]+q)
    print(f,'ms prod scan',*names)
    for k in sorted(m):
        print('slow' if k else 'fast',len(m[k]),*[round(median(v),4) for v in zip(*m[k])])
