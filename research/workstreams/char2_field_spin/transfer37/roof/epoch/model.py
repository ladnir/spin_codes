"""Audit linked steady loops. Distances are instruction positions, not cycles."""
import census as c
from pathlib import Path
import re
from statistics import median
funcs=dict(c.parse(Path('asm.txt').read_text()).values())
print('symbol instructions peak mean carries writes loads load_B gf logic perm floor first4_gap_min/median/max writes128 loads128 bytes')
for name in dict.fromkeys(x.split(',')[-1][:-1] for x in Path('map.inc').read_text().splitlines()):
    fn=funcs[name]
    a,b=c.loops(fn)[0]
    body=fn[a:b]
    x=c.census(body)
    v=c.live(body,True)
    assert not any('rsp' in i.args or 'rbp' in i.args for i in fn)
    assert x['prefetch']==16 and x['store_bytes']==1024
    assert sum('[rdi+' in i.args for i in body)==64
    assert sum(i.op=='movzx' for i in body)==64
    w=[int(bool(re.match(r'[xyz]mm',i.args))) for i in body]
    l=[int('[' in i.args and not i.op.startswith('prefetch') and not i.op=='vmovntdq') for i in body]
    def peak(flags):
        return max(sum((flags*2)[j:j+128]) for j in range(len(body)))
    g=x['gf_mul']+x['gf_affine']
    p=x['shuffle']+x['insert']
    u=x['xor']+x['ternary']
    floor=max(g,p,(g+p+u)/2,x['store_bytes']/32,x['load_bytes']/64,
              (x['loads']+x['stores']+x['prefetch'])/3,(x['instructions']-1)/6)
    # Track the producer of each final lane and its first arithmetic consumer
    # across two iterations. Record only the first quartet of routed vectors.
    pending={}
    gaps={}
    for j,i in enumerate(body*2):
        if i.op=='vinserti32x4' and i.args.endswith(',0x3'):
            pending[i.args.split(',')[0]]=j
        if j>=len(body) and i.op.startswith(('vpxor','vpternlog','vgf')):
            for r in re.findall(r'zmm\d+',i.args.partition(',')[2]):
                if r in pending and len(gaps)<4:
                    gaps[r]=j-pending.pop(r)
    assert len(gaps)==4
    ds=list(gaps.values())
    print(name,len(body),v['max_live'],v['mean_live'],len(v['live_in']),sum(w),x['loads'],x['load_bytes'],g,u,p,
          floor,f'{min(ds)}/{median(ds)}/{max(ds)}',peak(w),peak(l),fn[b].pc-fn[a].pc)
