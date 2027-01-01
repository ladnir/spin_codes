"""Schedule the route reads of the 2^20 joint ID 3 scan. SysV, 8192 records per row."""
from pathlib import Path
import re,sys
from plans import plans
src=Path('../final/gen_j3.S').read_text()
gp=['rax','rbx','r14','r15','r8','r12','r11','rbp']
low=['eax','ebx','r14d','r15d','r8d','r12d','r11d','ebp']
def offset(i):return (i//16)*32+(i%4)*8+(i%16//4)*2
assert sorted(offset(i) for i in range(64))==list(range(0,128,2))

def kernel(w=0,c=4,g=4,place='normal',lead=96,mode='scalar',span=0,save='mask'):
    gp[6:]=['rbp','r10' if save=='fixed' else 'r11']
    low[6:]=['ebp','r10d' if save=='fixed' else 'r11d']
    if suite in ('scalar','isolate'):
        gp[6:]=['r11','rbp']
        low[6:]=['r11d','ebp']
    if not w:return src
    assert 4<=c<=w<=8 and g<=w
    t=src.replace('    push rbx','    push rbp\n    push rbx').replace('    pop rbx','    pop rbx\n    pop rbp')
    t=t.replace('    lea r12, [r8*8+2432]\n','').replace('    add r11, rdx','    add r11, rdx\n    kmovq k2,r11')
    t=t.replace('[rdx+r8]','[rdx+16384]').replace('[rdi+r12]','[rdi+133504]')
    t=t.replace('    add rdi, r12','    add rdi, 133504\n    kmovq r11,k2')
    if save=='vector':t=t.replace('kmovq k2','vmovq xmm30').replace('kmovq r11,k2','vmovq r11,xmm30')
    if save=='none':
        assert w<=7 and (w<7 or gp[6]=='rbp')
        t=t.replace('    kmovq k2,r11\n','').replace('    kmovq r11,k2\n','')
    if save=='early':
        t=t.replace('    kmovq r11,k2\n','')
    if save=='fixed':
        # Derive the boundary from the 128 KiB aligned benchmark destination.
        # r10 is free throughout the body. One final peeled epoch remains.
        t=t.replace('    kmovq k2,r11\n','').replace('    kmovq r11,k2\n','')
        t=t.replace('cmp rdx,r10\nje .Llast','')
        t=t.replace('cmp rdx,r10\njne .LscanBatch','lea r10,[rsi+1024]\ntest r10d,131071\njne .LscanBatch')
        assert w<=7 or c<=7
    if save=='old':
        assert w==4
        t=src
    if mode=='setup':return t
    def decode(i,nextrow=False):
        off=offset(i)+(128 if nextrow else 0)
        return f'movzx {low[i%w]},WORD PTR [rdx+{off}]'
    a=t.index('sub r10,128\n')+len('sub r10,128\n')
    b=t.index('.p2align 5' if save=='fixed' else 'cmp rdx,r10',a)
    t=t[:a]+''.join(decode(i)+'\n' for i in range(c))+t[b:]
    if mode.startswith('across'):
        t=t[:a]+''.join(packet(j,0)+'\n' for j in crossing(mode))+t[a:]
    for label in ('.LscanBatch:', '.Llast:'):
        a=t.index(label)+len(label)+1
        b=t.index('add r13,1024',a)
        steady=label=='.LscanBatch:'
        raw=t[a:b].splitlines()
        # Demand operands in program order; remove old index reads and T0s.
        raw=[s for s in raw if not s.startswith(('movzx','prefetcht0'))]
        slots=[i for i,s in enumerate(raw) if '[rdi+' in s]
        assert len(slots)==64
        before=[[] for _ in raw]
        for i,k in enumerate(slots):
            assert gp[i%4]+'*8' in raw[k]
            raw[k]=raw[k].replace(gp[i%4]+'*8',gp[i%w]+'*8')
        # Issue groups of g new indices at the earliest point where all
        # their named destinations are free. Values survive through scratch use.
        i=c
        while i<64:
            n=min(g,64-i,w-i if i<w else g)
            first=slots[i+n-w-1]+1 if i+n>w else 0
            if place=='normal' and first==0:first=slots[0]
            if place=='late':first=max(first,slots[max(0,i-w+n)])
            if place=='hints' and not first:first=2 if steady else 0
            assert first<=slots[i]
            before[first].extend(decode(j) for j in range(i,i+n))
            i+=n
        if steady:
            point=len(raw)-lead
            assert point>slots[-1]
            # Preserve the original hint order. Keep the first c indices
            # live on the back edge. Temporarily borrow uncommitted names.
            for j in range(7,c-1,-1):
                before[point]+=[decode(j,True),f'prefetcht0 [rdi+{gp[j%w]}*8]']
            seq=list(range(c-1,3,-1))+list(range(4))
            before[point].extend(decode(j,True) for j in seq)
            before[point].extend(f'prefetcht0 [rdi+{gp[j]}*8]' for j in seq)
        body=[x for bucket,s in zip(before,raw) for x in bucket+[s]]
        if not steady and save=='early':
            body.insert(len(body)-80,'kmovq r11,k2')
        if mode=='hint':
            assert w==c==4
            if steady:
                p=next(j for j,s in enumerate(body) if 'rdx+154]' in s)
                body[p:p+16]=raw_hints()
        elif mode!='scalar':body=vectorize(body,mode,span,steady)
        t=t[:a]+'\n'.join(body)+'\n'+t[b:]
    return t

def crossing(mode):
    return {'across2':range(2),'across4':range(2,6),'across6':range(6),
            'across8':range(6)}[mode]
def packet(j,base):
    return f'vmovdqu16 xmm{[28,29,18,19,20,21][j]},XMMWORD PTR [rdx+{base+16*j}]'
def vectorize(body,mode,span,steady):
    if mode.startswith('wide'):
        mask=int(mode[4:])
        for q in range(4):
            if not mask&(1<<q):continue
            regs=[12,13,14,15] if q!=3 else [5,7,17,30]
            first=None
            for j,s in enumerate(body):
                if not s.startswith('movzx'):continue
                off=int(s.split('+')[1][:-1])
                if off//32!=q:continue
                if first is None:first=j
                dst=s.split()[1].split(',')[0]
                body[j]=f'vpextrd {dst},xmm{regs[off%32//8]},{off%8//2}'
            p=max(0,first-span)
            if q in (1,2):
                last=max([i for i,s in enumerate(body[:first]) if 'vpextrd' in s]+[-1])
                p=max(p,last+1)
            body[p:p]=[f'vpmovzxwd xmm{regs[i]},QWORD PTR [rdx+{q*32+i*8}]' for i in range(4)]
        return body
    if mode.startswith('pair'):
        # Eight distinct GPRs. Four packed reads, four zero extensions
        # and four shifts for eight usable route addresses.
        mask=int(mode[4:])
        result=[]
        i=0
        while i<len(body):
            if body[i].startswith('movzx'):
                off=int(body[i].split('+')[1][:-1])
                if off<128 and mask&(1<<(off//32)):
                    assert off%4==0
                    assert [int(x.split('+')[1][:-1]) for x in body[i:i+8]]==[off+8*k+z for z in (0,2) for k in range(4)]
                    for k in range(4):result.append(f'mov {low[k+4]},DWORD PTR [rdx+{off+8*k}]')
                    for k in range(4):
                        result.append(f'movzx {low[k]},{["r8w","r12w","bp","r11w"][k]}')
                    for k in range(4):result.append(f'shr {low[k+4]},16')
                    i+=8
                    continue
            result.append(body[i])
            i+=1
        return result
    if mode.startswith('across'):
        for i,op in enumerate(body):
            if not op.startswith('movzx'):continue
            x=int(op.split('+')[1][:-1])
            j=x%128//16
            if j not in crossing(mode):continue
            dst=op.split()[1].split(',')[0]
            body[i]=f'vpextrw {dst},xmm{[28,29,18,19,20,21][j]},{x%16//2}'
        if steady:
            if 2 in crossing(mode):
                assert span<=64
                pos=len(body)-span
                assert not any(re.search(r'[xyz]mm(18|19|20|21)\b',s) for s in body[pos:])
                body[pos:pos]=[packet(j,128) for j in range(2,6)]
            if 0 in crossing(mode):
                pos=next(i for i,s in enumerate(body) if s.startswith('vpextrw') and i>180)
                pos-=span
                assert not any(re.search(r'[xyz]mm(28|29)\b',s) and not s.startswith('vpextrw') for s in body[pos:])
                body[pos:pos]=[packet(j,128) for j in range(2)]
        if mode!='across8':return body
        mode='tail'
        span=32
    # Use xmm12..17 before arithmetic starts, then xmm5,7 before feedback.
    packets={'all':range(8),'head':range(2),'tail':range(6,8),'middle':range(2,6),
             'half':range(4),'six':range(6)}[mode]
    regs=[12,13,14,15,16,17,5,7]
    first={}
    for j,line in enumerate(body):
        if not line.startswith('movzx'):continue
        ix=int(line.split('+')[1][:-1])
        k=ix//16
        if k not in packets:continue
        first.setdefault(k,j)
        dst=line.split()[1].split(',')[0]
        body[j]=f'vpextrw {dst},xmm{regs[k]},{ix%16//2}'
    for k,i in reversed(list(first.items())):
        p=max(0,i-span)
        body[p:p]=[f'vmovdqu16 xmm{regs[k]},XMMWORD PTR [rdx+{k*16}]']
    return body

def raw_hints():
    p=src.index('movzx eax,WORD PTR [rdx+154]')
    return src[p:].splitlines()[:16]
suite=sys.argv[1]
configs=plans(suite)
assert 1<=len(configs)<=36 and configs[0]==()
mapping=[]
for i,cfg in enumerate(configs):
    asm=kernel(*cfg)
    assert i or asm==src
    Path(f'gen_j{i}.S').write_text(asm.replace('joint3',f'joint{i}'))
    mapping.append(f'KERNEL({i},p3_0,p3_32,mix_input1_1_128,mix_nt_1_128,joint{i},4,38,1,128,0,2)')
    print(i,*cfg)
Path('map.inc').write_text('\n'.join(mapping)+'\n')
Path('cases.inc').write_text(''.join(f'GO({i});\n' for i in range(len(configs))))
v=Path('../final/verify.py').read_text()
Path('verify.py').write_text(re.sub(r'\[38, [^\]]+\]\[v\]', '38',v))
bench=Path('../final/bench.cpp').read_text().replace('lg>=13&&lg<=20','lg==20')
if any('fixed' in cfg for cfg in configs):
    bench=bench.replace('produce(in.p,p.k*planes);','require((reinterpret_cast<uintptr_t>(out.p)&131071)==0,"alignment");produce(in.p,p.k*planes);')
Path('bench.cpp').write_text(bench.replace('j=-3','j=-(planes==1?8:3)'))
