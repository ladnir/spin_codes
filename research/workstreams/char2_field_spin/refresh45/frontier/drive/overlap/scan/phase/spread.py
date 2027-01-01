"""Reschedule only the route and refresh hints in the verified scan."""
from pathlib import Path
import re,sys
src=Path('scan.S').read_text()
header,body=src.split('.text',1)
print(header)
def emit(label,name):
    a=body.splitlines()
    start=a.index('1:')+1
    p=a[start:start+12]
    assert all('prefetcht0' in x for x in p)
    del a[start:start+12]
    pos,step,route,key,order,*more=map(int,label.split('_'))
    mode=more[0] if more else 0
    if mode:
        x=[i for i,l in enumerate(a) if l.startswith(' prefetcht1 [r10')]
        assert len(x)==32
        if mode<6:
            q=[a[i] for i in x]
            for i in x[::-1]:a.pop(i)
            shift=(0,0,120,240,340,400)[mode]
            gap=(0,28,22,19,16,13)[mode]
            for j in reversed(range(32)):a.insert(start+shift+gap*j,q[j])
        elif mode<=9:
            subset={6:range(4),7:range(4,12),8:range(12),9:range(12)}[mode]
            for j in reversed(subset):
                r='rcx' if j<4 else 'rdx'
                disp=256*(route+5)+64*j if j<4 else 512*(key+5)+64*(j-4)
                hint='prefetcht1' if mode!=9 else 'prefetcht0'
                a.insert(x[j*2],f' {hint} [{r}+{disp}]')
        else:
            stride=mode-10
            for j,i in enumerate(x):a[i]=f' prefetcht1 [r10+{512*(j*stride%32)}]'
    for i in range(12):
        p[i]=f' prefetcht0 [rcx+{256*route+64*i}]' if i<4 else f' prefetcht0 [rdx+{512*key+64*(i-4)}]'
    if order==1:p=p[4:]+p[:4]
    if order==2:p=[p[j] for i in range(4) for j in (i,4+2*i,5+2*i)]
    assert start+pos+11*step<a.index(' lea r13,[rcx+256]')
    for i in reversed(range(12)):a.insert(start+pos+i*step,p[i])
    print('.text'+'\n'.join(a).replace('stream438',name))
if sys.argv[1:2]==['release']:
    emit(sys.argv[2],'spread438')
    sys.exit(0)
defs=[]
cases=[]
for i,label in enumerate(sys.argv[1:]):
    name='stream438' if label=='ref' else f'hint{i}'
    if label!='ref':emit(label,name)
    defs.append(f'extern "C" Hand {name};')
    cases.append(f'case {i}:return encode<{name},pmc>(c,acc);')
defs.append(f'constexpr int nc={len(cases)};\nconst char* names[]={{'+','.join('"'+x+'"' for x in sys.argv[1:])+'};')
defs.append('constexpr bool diagnostic[nc]={};')
Path('cases.inc').write_text('\n'.join(cases)+'\n')
Path('variants.h').write_text('\n'.join(defs)+'\n')
