from pathlib import Path
import re
import census as c
fs=dict(c.parse(Path('asm.txt').read_text()).values())
print("body instr peak mean writes readB writeB gf logic perm floor codeB")
for name,fn in sorted(fs.items()):
    if not name.startswith(('mix_','scanPad','p3_')):continue
    lo,hi=c.loops(fn)[0]
    body=fn[lo:hi]
    assert not any('rsp' in i.args or 'rbp' in i.args for i in body)
    v=c.live(body,True)
    x=c.census(body)
    g=x['gf_mul']+x['gf_affine']
    p=x['shuffle']+x['insert']
    u=x['xor']+x['ternary']
    out=x['store_bytes']
    if name.startswith('mix_'):assert out==512*int(name.split('_')[-2])*{'quad':4,'double':2,'earlyDouble':2}.get(name.split('_')[1],1)
    writes=sum(bool(re.match(r'[xyz]mm',i.args)) for i in body)
    floor=max(g,p,(g+p+u)/2,out/32,x['load_bytes']/64,
              (x['loads']+x['stores']+x['prefetch'])/3,(len(body)-1)/6)
    print(name,len(body),v['max_live'],v['mean_live'],writes,x['load_bytes'],out,g,u,p,round(floor,2),fn[hi].pc-fn[lo].pc)
