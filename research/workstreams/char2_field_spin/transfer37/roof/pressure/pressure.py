"""Count linked assembly bodies, including folded memory operations."""
import census as c
import re
from pathlib import Path
funcs=dict(c.parse(Path('asm.txt').read_text()).values())
print("symbol peak mean instructions writes loads_B stores_B gf logic shuffle slots_floor")
for name in ['parity0','parity32','mixAsm','scanAsm']+[f'p{i}_{off}' for i in range(1,7) for off in [0,32]]+[f'm{i}' for i in range(1,4)]+[f's{i}' for i in range(1,21 if Path('combine.in').exists() else 15)]:
    body=funcs[name]
    a,z=c.loops(body)[0]
    body=body[a:z]
    v=c.live(body,True)
    x=c.census(body)
    assert not any('rsp' in inst.args or 'rbp' in inst.args for inst in body)
    writes=sum(bool(re.match(r'[xyz]mm',inst.args)) for inst in body)
    g=x['gf_mul']+x['gf_affine']
    p=x['shuffle']+x['insert']
    u=x['xor']+x['ternary']
    floor=max(g,p,(g+p+u)/2,x['store_bytes']/32,x['load_bytes']/64,
              (x['loads']+x['stores']+x['prefetch'])/3,(x['instructions']-1)/6)
    print(name,v['max_live'],v['mean_live'],x['instructions'],writes,x['load_bytes'],x['store_bytes'],g,u,p,round(floor,2))
