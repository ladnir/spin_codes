"""Check seed/variant coverage, comparisons and independent stage timing."""
from collections import defaultdict
from statistics import median
import subprocess,sys,re
d=defaultdict(dict)
tags={}
passed=0
for line in open(sys.argv[1]):
    if line.startswith("dense-pass"):
        assert 'R=4096 bytes=33554432 variants=4' in line
        passed+=1
        continue
    run,seed,split,i,id,ms,producer,tag=line.split()
    seed,split,i,id=map(int,(seed,split,i,id))
    assert run=="run" and 0<=id<4 and split in (0,1)
    assert tags.setdefault((seed,i),tag)==tag
    assert i not in d[seed,id,split]
    assert float(ms)>float(producer)>=0 and (float(producer)>0)==bool(split)
    d[seed,id,split][i]=(float(ms),float(producer),float(ms)-float(producer))
seeds=(113,271,577)
assert passed==len(seeds) and len(d)==24
for v in d.values(): assert set(v)==set(range(23))
print("id seed full_ms producer_ms routed_ms")
for id in range(4):
    samples=[]
    for seed in seeds:
        val=[median(row[i] for row in d[seed,id,int(i>0)].values()) for i in range(3)]
        print(id,seed,*("%.5f"%t for t in val))
        samples.append(val)
    print(id,"median",*("%.5f"%median(col) for col in zip(*samples)))
print("static function counts (including prologue/epilogue)")
for fun in re.split(r'^\w+ <',subprocess.check_output('objdump -Cd -Mintel raw'.split(),text=True),flags=re.M):
    name=fun.split('>:',1)[0]
    if name.startswith("void raw::scan<"):
        print(name.split('>(')[0], 'vector stack references',
              sum('zmm' in line and ('[rsp' in line or '[rbp-' in line) for line in fun.splitlines()),
              'GF',fun.count('vgf2p8'))
