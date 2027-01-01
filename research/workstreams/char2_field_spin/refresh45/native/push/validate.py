"""Validate an uninterrupted and split replay, and count emitted scan instructions."""
from pathlib import Path
from statistics import median
import re,sys,subprocess

def check(path,n):
    values={}
    tags={}
    checked=[]
    for row in Path(path).read_text().splitlines():
        fields=row.split()
        if fields[0]=='checked':
            checked.append(tuple(map(int,fields[1:])))
            continue
        label,s,split,i,k,t,p,v=fields
        key=tuple(map(int,(s,split,i,k)))
        assert label=='sample' and key not in values
        assert float(t)>float(p)>=0 and bool(float(p))==bool(int(split))
        assert tags.setdefault((s,i),v)==v
        values[key]=(float(t),float(p),float(t)-float(p))
    seeds=[113,271,577]
    assert checked==[(113,256,4,1)]+[(s,4096,4,1) for s in seeds]
    assert len(values)==len(seeds)*2*4*n
    for k in range(4):
        med=[]
        for s in seeds:
            med.append([median(values[s,int(j!=0),i,k][j] for i in range(n))
                        for j in range(3)])
        print('id',k,'full/outer/scan',*(round(median(col),6) for col in zip(*med)),
              'by seed',[m[0] for m in med])

def inspect():
    raw=subprocess.check_output(['objdump','-d','--no-show-raw-insn','-Mintel','fast'],text=True)
    for name in ('fft0','fft128','emit8','carry2','carry3','carry0'):
        block=raw.split('<'+name+'>:\n')[1].split('\n\n')[0].splitlines()
        branch=next(l for l in block if re.search(r'\bjne\b',l))
        head=int(re.search(r'jne\s+([0-9a-f]+)',branch)[1],16)
        loop=[l for l in block[:block.index(branch)+1] if int(l.split(':')[0],16)>=head]
        assert not any('rsp' in l or 'rbp' in l or 'call' in l for l in loop)
        print(name,len(loop),'instructions,',sum('vgf2p8' in l for l in loop),
              'GFNI,',sum('vpermb' in l for l in loop),'VPERMB, no stack references in loop')

if __name__=='__main__':
    if not __debug__: raise RuntimeError("enable assertions")
    check(sys.argv[1],int(sys.argv[2]))
    inspect()
