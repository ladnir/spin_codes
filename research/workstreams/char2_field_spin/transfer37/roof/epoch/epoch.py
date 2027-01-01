"""Rotate routed input loads across the loop back edge. Emit explicit ZMM names."""
import re
from pathlib import Path

base=Path('gen_s17.S').read_text()
start=base.index('.LscanBatch:')+len('.LscanBatch:')
end=base.index('add r13,1024',start)
head=base[:base.rindex('.p2align',0,start)]
loop=[s.strip() for s in base[start:end].splitlines() if s.strip()]
tail=base[end:]
step=tail[:tail.index('    cmp rdx')]
exitcode=tail[tail.index('    add rdi'):]
assert 'zmm22' not in '\n'.join(loop)
r32=['eax','ebx','r14d','r15d']
r64=['rax','rbx','r14','r15']
# Associate address producers to loads by running the four scalar chains.
def rewrite(dest):
    pending={}
    alias={}
    keep=[]
    seen=set()
    for l in loop:
        if l.startswith('movzx'):
            g=r32.index(l.split()[1].split(',')[0])
            off=int((l.split('[rdx')[1][:-1] or '0'),0)
            assert g not in pending and off%2==0
            pending[g]=off//8,off//2%4
            if off//8>=len(dest):keep.append(l)
            continue
        if '[rdi+' in l:
            g=r64.index(l.split('[rdi+')[1].split('*')[0])
            k,b=pending.pop(g)
            assert (k,b) not in seen
            seen.add((k,b))
            reg=int(re.search(r'[xz]mm(\d+)',l)[1])
            assert reg==[8,18][k//4%2]+k%4
            if b==0:
                alias.pop(reg,None)
                if k<len(dest):alias[reg]=dest[k]
            if k<len(dest):continue
        if l.startswith('vpbroadcastd'):
            alias.pop(int(re.search(r'zmm(\d+)',l)[1]),None)
        keep.append(re.sub(r'zmm(\d+)',lambda m:'zmm'+str(alias.get(int(m[1]),int(m[1]))),l))
    assert len(seen)==64 and not pending
    return keep

def route(dest,baseoff,style):
    # Four available GPRs after the last current input. Group scalar
    # addresses first or leave an adjacent scalar/vector pair per lane.
    pairs=[]
    for k,z in enumerate(dest):
        for b in range(4):
            g=k%4
            a=f'movzx {r32[g]},WORD PTR [rdx+{baseoff+8*k+2*b}]'
            src=f'XMMWORD PTR [rdi+{r64[g]}*8]'
            v=f'vinserti32x4 zmm{z},zmm{z},{src},{b}' if b else f'vmovdqa32 xmm{z},{src}'
            pairs.append([a,v])
    if style=='chain':return pairs
    waves=[]
    for i in range(0,len(pairs),16):
        for b in range(4):
            p=pairs[i+b:i+16:4]
            waves.extend([list(t) for t in zip(*p)])
    return waves

def emit(name,n,span,style):
    dest=list(range(22,22+min(9,n)))
    if n==10:dest.insert(0,16)
    body=rewrite(dest)
    groups=route(dest,128,style)
    idx=max(i for i,l in enumerate(body) if '[rdi+' in l)+1
    if n==10:
        idx=max(idx,1+max(i for i,l in enumerate(body) if re.search(r'\bzmm16\b',l)))
        first_write=next(i for i,l in enumerate(body) if re.match(r'\w+ zmm16,',l))
        assert 'zmm16' in body[first_write-2] or any('zmm16' in l for l in body[:first_write])
    idx=max(idx,len(body)-span)
    steady=body.copy()
    # span is an upper bound in original instruction positions. Zero
    # places all work at the back edge, holding the load grouping fixed.
    for j in reversed(range(len(groups))):
        at=idx+(len(body)-idx)*j//len(groups)
        steady[at:at]=groups[j]
    seed=[l for group in route(dest,0,style) for l in group]
    emitloops(name,seed,steady,body)
    print(name,n,span,style,len(body)-idx,len(seed),dest)

def emitloops(name,seed,steady,body):
    assert len(steady)==len(loop)
    # Last epoch uses the prefetched registers and issues no next loads.
    text='\n'.join([head,'sub r10,128',*seed,'cmp rdx,r10','je .Llast',
                    '.p2align 5','.LscanBatch:',*steady,step,'cmp rdx,r10',
                    'jne .LscanBatch','.Llast:',*body,step,exitcode])
    Path('gen_s'+name[1:]+'.S').write_text(text.replace('s17',name))

cfg=[(0,0,'chain')]
for n in (1,2,4,6,8,10):
    for span in (0,64,200):
        cfg.append((n,span,'chain'))
for n in (4,8,10):
    for span in (0,64,200):
        cfg.append((n,span,'wave'))
def bind(symbols):
    Path('map.inc').write_text(''.join(f'KERNEL({i},p3_0,p3_32,mixAsm,{s})\n' for i,s in enumerate(symbols)))
    Path('cases.inc').write_text(''.join(f'GO({i});\n' for i in range(len(symbols))))

if __name__=='__main__':
    symbols=['s17','s19']
    for i,c in enumerate(cfg,2):
        name='spipe'+str(i)
        emit(name,*c)
        symbols.append(name)
    bind(symbols+['s17'])
