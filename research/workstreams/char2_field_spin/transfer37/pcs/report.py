"""Check the complete pass matrix, wire arithmetic and counterbalanced medians."""
import re
from collections import defaultdict
from pathlib import Path
from statistics import median

fields = 'encode leaves parents commit random eval open serialize parse verify wire messages words siblings conversion'.split()
samples = defaultdict(list)
roots, values = {}, {}
arms = ('gf','spin','bits')
lengths = (16,18,20)
for p in range(1,4):
    lines = Path(f'pass{p}.log').read_text().splitlines()
    assert len(lines)==9*7
    for i in range(0,len(lines),7):
        assert lines[i]=='backend,vpclmul512'
        arm,k,ps,root,value = re.fullmatch(
            r'checked,(\w+),(\d+),(\d+),(\[.*\]),(B128\(0x[0-9a-f]+\))',lines[i+1]).groups()
        k=int(k)
        n=2*k
        assert int(ps)==p and arm in arms and k in [1<<l for l in lengths]
        assert roots.setdefault((arm=='gf',k),root)==root
        assert values.setdefault(arm=='bits',value)==value
        q,d=(527,37) if arm=='gf' else (2045,10)
        a=(n*d//100+3)//3
        def ok(m):return (1<<128)*pow(n-a,m)<((1<<28)-a)*pow(n,m)
        assert ok(q) and not ok(q-1)
        for j,line in enumerate(lines[i+2:i+7],1):
            tag,kind,kk,pp,jj,qq,*rest=line.split(',')
            assert (tag,kind,int(kk),int(pp),int(jj),int(qq))==('row',arm,k,p,j,q)
            r=dict(zip(fields,map(float,rest),strict=True))
            assert r['messages']==2*k
            assert r['words']%((1<<25)//k)==0
            assert 0<r['words']<=q*((1<<25)//k)
            assert 0<r['siblings']<=q*(n.bit_length()-1)
            assert r['wire']==24+16*(r['words']+r['messages'])+32*r['siblings']
            assert r['encode']>r['conversion']>=0 and (r['conversion']>0)==(arm=='gf')
            assert r['commit']>=r['encode']+r['parents']+r['leaves']>0
            r['core']=r['encode']-r['conversion']
            r['prover']=r['commit']+r['open']
            r['mib']=r['wire']/2**20
            samples[arm,k,p].append(r)

def summary(arm,k,key):
    rows=[samples[arm,k,p] for p in (1,2,3)]
    assert all(len(r)==5 for r in rows)
    return [median(r[key] for r in group) for group in rows]
def med(arm,k,key):return median(summary(arm,k,key))
def show(keys):
    print("arm lgK",*keys)
    for lg in lengths:
        for arm in arms:
            print(arm,lg,*[f'{med(arm,1<<lg,key):.4f}' for key in keys])
show(['commit','open','prover','mib','verify','serialize','parse'])
show(['encode','conversion','core','leaves','parents','random','eval','wire'])
for lg in lengths:
    k=1<<lg
    for arm in arms:
        print(arm,lg,"pass medians"," ".join(key+"="+",".join(f'{v:.3f}' for v in summary(arm,k,key)) for key in ('commit','open','prover','mib')))
    extra=med('gf',k,'prover')-med('spin',k,'prover')
    saved=med('spin',k,'wire')-med('gf',k,'wire')
    print(lg, f'field delta {extra:.3f} ms, saved {saved/2**20:.4f} MiB ({100*saved/med("spin",k,"wire"):.2f}%)')
    if extra>0:print(f'  one serialized transfer crossover {8*saved/extra/1e6:.3f} Gbit/s (excludes serialization, parse and verify)')
print("verified",len(samples),"warmups,",sum(map(len,samples.values())),"timed commits and decoded openings")
