"""Static hot-loop roofline. Takes the original and final disassemblies."""
import sys,math
from collections import Counter
from pathlib import Path
import census as c
stock=c.analyze(c.parse(Path(sys.argv[1]).read_text()),8192,32)
funcs=dict(c.parse(Path(sys.argv[2]).read_text()).values())
parts={}
for name in ('parity0','parity32','mixAsm','scanAsm'):
    body=funcs[name]
    a,z=c.loops(body)[0]
    x=body[a:z]
    parts[name]=c.census(x)
    print(name,parts[name],c.live(x,True))
def issue(C,label):
    g=C['gf_mul']+C['gf_affine']
    p=C['shuffle']+C['insert']
    v=g+p+C['xor']+C['ternary']
    a=C['loads']+C['stores']+C['prefetch']
    bounds=dict(vector=v/2,gf=g,shuffle=p,shared=(g+p)*2/3,
        address=a/3,dispatch=(C['instructions']-1)/6,
        load=C['load_bytes']/64,store=C['store_bytes']/32)
    print(label,'G',g,'P',p,'V',v,'A',a,'L',C['load_bytes'],'S',C['store_bytes'],
          {k:round(val,2) for k,val in bounds.items()})
    return max(bounds.values())
def times(o,i):
    cpr=(o+i*16)/512
    print('outer',o,'inner',i,'cycles/input',cpr,'K20 ms at nominal 4.5GHz',cpr*(1<<20)/4.5e6)
O=Counter({k:v//16 for k,v in stock['totals']['outer'].items()})
I=Counter(stock['blocks']['epoch']['per_body'])
times(issue(O,'compiled outer'),issue(I,'compiled inner'))
O=sum((parts[k] for k in ['parity0','parity32'] for j in range(8)),Counter())
O+=sum((parts['mixAsm'] for j in range(32)),Counter())
I=parts['scanAsm']
times(issue(O,'assembly outer'),issue(I,'assembly inner'))
print('assembly total per 512',O)
print('assembly total per 64 emitted',I)
