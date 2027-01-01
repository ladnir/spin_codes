"""Linked loop liveness, overlap, and destination density for each coset."""
import census as c
from pathlib import Path
import re
fs=dict(c.parse(Path('asm.txt').read_text()).values())
print('id mixer prefix ins peak mean live_in destinations max_per_96 prefix_loads_before_last_NT')
for idx in range(1,len(Path('layout.txt').read_text().splitlines())):
    f=fs['produceTile'+str(idx)]
    for side,(a,b) in zip((0,32),c.loops(f)[1:3]):
        loop=f[a:b]
        live=c.live(loop,True)
        dest=[int(bool(re.match(r'[xyz]mm\d+,',i.args))) for i in loop]
        burst=max(sum((dest*2)[j:j+96]) for j in range(len(loop)))
        nt=max(j for j,i in enumerate(loop) if i.op=='vmovntdq')
        loads=sum('[r14' in i.args for i in loop[:nt])
        assert sum('[r14' in i.args for i in loop)==16
        assert not any('rsp' in i.args for i in loop)
        print(idx,side,32-side,len(loop),live['max_live'],live['mean_live'],
              len(live['live_in']),sum(dest),burst,loads)
