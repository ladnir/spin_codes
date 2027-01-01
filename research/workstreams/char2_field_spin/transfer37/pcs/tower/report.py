"""Verify all measured operations and compare same-challenge proof digests."""
from pathlib import Path
from collections import defaultdict
from statistics import median
import re

arms=('gf','t1','t10','spin','fastspin')
fields='encode leaves parents commit random eval open serialize parse verify bytes messages words siblings conversion'.split()
samples=defaultdict(list)
roots={}
values=set()
wires={}
sizes={}
def unique(d,key,v):
    assert v==d.setdefault(key,v),key

def parse(file,order,ps,count):
    lines=iter(Path(file).read_text().splitlines())
    for arm,lg in order:
        k=1<<lg
        spin=arm in ('spin','fastspin')
        q=2045 if spin else 527
        assert next(lines)=='backend,vpclmul512'
        fixture=next(lines).split(',')
        assert fixture[:3]==['fixture',arm,str(k)]
        for j in range(count+1):
            label,mode,kk,p,i,digest,setup=next(lines).split(',')
            assert (label,mode,int(kk),int(p),int(i))==('wire',arm,k,ps,j)
            assert re.fullmatch('[a-f0-9]{64}',digest)
            assert (int(setup)>0)==(arm.startswith('t') and int(arm[1:])>=3)
            unique(wires,(spin,k,ps,j),digest)
            if not j:
                m=re.fullmatch(r'checked,(\w+),(\d+),(\d+),(\[.*\]),(B128\(0x[0-9a-f]+\))',next(lines))
                assert m.groups()[:3]==(arm,str(k),str(ps))
                unique(roots,(spin,k),m.group(4))
                values.add(m.group(5))
                continue
            row=next(lines).split(',')
            assert row[:6]==['row',arm,str(k),str(ps),str(j),str(q)]
            r=dict(zip(fields,map(float,row[6:]),strict=True))
            assert r['messages']==2*k
            rows=(1<<25)//k
            assert r['words']%rows==0 and 0<r['words']<=q*rows
            assert 0<r['siblings']<=q*(lg+1)
            assert r['bytes']==24+16*(r['words']+r['messages'])+32*r['siblings']
            unique(sizes,(spin,k,ps,j),r['bytes'])
            assert r['commit']>=r['encode']+r['parents']+r['leaves']>0
            assert (r['conversion']>0)==(arm in ('gf','t1'))
            assert (r['eval']>0)==(arm in ('gf','spin'))
            r.update(setup=int(setup)/1e6,fixture=float(fixture[-1]),
                     fold=r['random']+r['eval'],total=r['commit']+r['open'],
                     mib=r['bytes']/2**20)
            samples[arm,lg,ps].append(r)
    assert not list(lines)

if Path('pilot.log').exists():
    for name,kinds,count in [('pilot','gf t3 t1 t2',1),('grid','t4 t5 t6 t7 t8 fastspin',2),
                             ('sched','t8 t9 t10 t11 t12 t13 t14',2)]:
        parse(name+'.log',[(a,16) for a in kinds.split()],0,count)
    print('Exploratory K16 fold ms (t8 appeared in two builds)')
    for i in range(1,15):
        print('t'+str(i),*(round(r['fold'],3) for r in samples['t'+str(i),16,0]))
for ps,exps,kinds in [(1,[16,18,20],['gf','t10','fastspin','t1','spin']),
                       (2,[20,16,18],['spin','t1','fastspin','t10','gf']),
                       (3,[18,20,16],['fastspin','gf','spin','t10','t1'])]:
    parse(f'pass{ps}.log',[(arm,lg) for lg in exps for arm in kinds],ps,4)
assert len(values)==1 and len(roots)==6
assert len({d for (_,_,p,_),d in wires.items() if p})==90
def passes(a,l,f):
    return [median(r[f] for r in samples[a,l,p]) for p in (1,2,3)]
def med(a,l,f):
    return median(passes(a,l,f))
for cols in ('encode conversion leaves parents commit fold setup open total mib verify',
             'fixture serialize parse bytes'):
    print("lgK arm",cols)
    for lg in (16,18,20):
        for a in arms:
            print(lg,a,*[f'{med(a,lg,f):.4f}' for f in cols.split()])
for lg in (16,18,20):
    for a in arms:
        print(lg,a,' '.join(key+'='+','.join(f'{n:.3f}' for n in passes(a,lg,key)) for key in ('commit','open','total')))
    for b in ('gf','t1','fastspin'):
        print(lg,'tower minus',b,*[f'{key}={med("t10",lg,key)-med(b,lg,key):.3f}' for key in ('commit','open','total','mib')])
    print(lg,'tower GFNI cycles/input for both folds at nominal frequency',round(med('t10',lg,'fold')*4.5e6/2**25,3))
print('Verified 45 warmups and 180 timed openings. All same-code proofs matched by BLAKE3 digest.')
