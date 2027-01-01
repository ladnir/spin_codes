"""Check linked hot loops. Count instructions per 512 records, excluding the prime."""
from pathlib import Path
import census as c
import re
from collections import Counter
fs=dict(c.parse(Path('asm.txt').read_text()).values())
def analyze(parts):
    n=Counter()
    peak=0
    for body,count,loop in parts:
        a=c.census(body)
        n.update({k:v*count for k,v in a.items()})
        peak=max(peak,c.live(body,loop)['max_live'])
        assert not any('rsp' in i.args for i in body)
    assert n['nt_bytes']==16384 and n['prefetch']==128
    return peak,*(n[k] for k in 'instructions loads load_bytes store_bytes gf_affine gf_mul xor ternary shuffle prefetch'.split())
def part(f,count):
    a,b=c.loops(fs[f])[0]
    return fs[f][a:b],count,True
print('id peak ins loads read_bytes write_bytes affine mul xor tern shuffle hints')
print(0,*analyze([part(k,n) for k,n in zip(('p3_0','p3_32','mix_input1_1_128','mix_nt_1_128'),(8,8,16,16))]))
for line in Path('layout.txt').read_text().splitlines()[1:]:
    idx,raw=line.split(' ',1)
    f=fs['produceTile'+idx]
    a,b=c.loops(f)[-1]
    body=f[a:b]
    repeats=list(map(int,Path('trips.txt').read_text().splitlines()[int(idx)-1].split()))
    loops=c.loops(body)[:-1]
    assert len(loops)==len(repeats),(idx,loops,repeats)
    steady=[]
    last=0
    for (l,h),n in zip(loops,repeats):
        steady.extend(body[last:l]+body[l:h]*n)
        last=h
    steady+=body[last:]
    assert sum('vmovntdq'==i.op for i in steady)==256
    print(idx,*analyze([(steady,1,True)]))
