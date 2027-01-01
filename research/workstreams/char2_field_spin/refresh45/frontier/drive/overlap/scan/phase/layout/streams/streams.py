"""Variants of the 32-stream producer. All addresses in bytes."""
from pathlib import Path
import re,sys
src=Path('rotated.S').read_text()
print(src[:src.index('.text')])
kernels=src[src.index('.text'):src.index('.global rot_end')]
inner=src[src.index('.global rot_scan'):src.index('.section .note')]
defs=['#pragma once']
cases=[]
def opt(flags,k,d=0):
    return next((int(f[len(k):]) for f in flags if re.fullmatch(k+r'\d+',f)),d)

def lead(s,d,pitch):
    # r10 holds outer count in bits 8..15, inner in 0..7. rax
    # walks the unrotated prefetch lines, wrapping once per tile.
    assert 4<=d<=32 and d%4==0
    base=d*pitch if d<32 else 512
    start=f' neg rax\n lea rax,[rax+r8+{base}]\n mov r10d,2048'
    s=s.replace(' mov eax,8',start).replace(' mov r10d,4',' mov r10b,4').replace(' mov r10d,3',' mov r10b,3')
    s=s.replace(' dec r10d',' dec r10b').replace(' dec eax',' sub r10d,256')
    s=s.replace(f' add r8,{pitch}\n',f' add r8,{pitch}\n add rax,{pitch}\n')
    if d<32:
        wrap=f' cmp r10d,{d*64+256}\n jne 9f\n sub rax,{32*pitch-512}\n9:\n'
        s=s.replace(' sub r10d,256',wrap+' sub r10d,256')
        assert s.count(' sub rax,')==4
    regs=['','+r11','+r12','+r13','+r14','+r15','+rbp','+rbx']
    for j,r in enumerate(regs):
        s=re.sub(r'(prefetch\w+) \[r8'+re.escape(r)+r'\+512\]',rf'\1 [rax+{j*64}]',s)
    return s

def interleave(s,sym,g):
    # One stream holds G consecutive slab lines per record block.
    jump=(524288-512)*g
    if g>1:s=s.replace(' add r8,524288',' add r8,512')
    if g==2:
        s=s.replace(' dec r10d',f' test r10d,1\n jz 9f\n add r8,{jump}\n9:\n dec r10d')
    elif g==4:
        s=s.replace('6:\n',f'6:\n add r8,{jump}\n')
    elif g in (8,16):
        s=s.replace('6:\n',f'6:\n mov r10d,eax\n dec r10d\n test r10d,{g//4-1}\n jnz 9f\n add r8,{jump}\n9:\n')
    s=re.sub(r'(prefetch\w+ \[r8[^\]]*)\+512\]',rf'\g<1>+{512*g}]',s)
    tail=src[src.index('.global rot_end'):src.index('.size rot_end')]+'.size rot_end, .-rot_end\n'
    tail=tail.replace(' mov r9d,4',' mov r10d,32\n mov r9d,4')
    assert 'mov r10d,32' in tail
    tail=tail.replace(' add rdx,rcx',f' add rdx,512\n dec r10d\n test r10d,{g-1}\n jnz 9f\n add rdx,{jump}\n9:')
    print('.text\n.p2align 6\n'+tail.replace('rot_end',sym+'tail'))
    b=inner.replace('rot_scan',sym+'scan')
    b=re.sub(r'movzx (\w+),WORD PTR \[(rcx|r13)\+(\d+)\]',lambda x:f'mov {x[1]},DWORD PTR [{x[2]}+{2*int(x[3])}]',b)
    b=b.replace('lea r13,[rcx+256','lea r13,[rcx+512').replace('add rcx,256','add rcx,512')
    b=re.sub(r'prefetcht(.) \[rcx\+(\d+)\]',lambda x:f'prefetcht{x[1]} [rcx+{2*int(x[2])}]\n prefetcht{x[1]} [rcx+{2*int(x[2])+64}]',b)
    b=re.sub(r'prefetcht1 \[r10\+(\d+)\]',lambda x:f'prefetcht1 [r10+{g*int(x[1])}]',b).replace('add r10,16384',f'add r10,{16384*g}')
    # All route offsets now include the slab. Preserve the final clamp.
    b=b[:b.index(' je 5f')]+b[b.index('5:\n'):]
    i=b.index(' mov eax,ebx\n shr eax,6')
    b=b[:i]+f''' mov eax,ebx
 shr eax,12
 neg eax
 inc eax
 and eax,255
 mov r11d,eax
 and eax,{8*g-1}
 shl eax,6
 shr r11d,{(8*g).bit_length()-1}
 imul r11d,r11d,{524288*g}
 add eax,r11d
 lea r10,[rdi+rax]
'''+b[b.index('6:\n jmp 1b',i):]
    print('.text\n.p2align 6\n'+b)
    defs.append(f'extern "C" Hand {sym}scan;\nextern "C" decltype(drive_emit) {sym}tail;')
    return s

def terminal(m,flags):
    r=m[2].splitlines()
    pf=[(i,x) for i,x in enumerate(r) if 'prefetch' in x]
    r=[x for x in r if 'prefetch' not in x]
    first=next(i for i,x in enumerate(r) if 'vpermb' in x)
    assert len(r)-first==56
    # Delay initial stores underneath independent multiplications of the next quartet.
    if opt(flags,'s'):
        stores=r[first+24:first+28]
        del r[first+24:first+28]
        for j,x in reversed(list(enumerate(stores))):
            r.insert(first+24+min(24,opt(flags,'s')+j*opt(flags,'j')),x)
    if opt(flags,'a'):
        for k in (1,0):
            load=f'[rcx+{k*64}]'
            reg=f'zmm{9+k}'
            n=opt(flags,'limit',8)
            for i,x in enumerate(r):
                if load in x and n>0:
                    r[i]=x.replace(load,reg)
                    n-=1
            r.insert(min(first,opt(flags,'a')-1+k*opt(flags,'gap')),f' vmovdqa64 {reg}, {load}')
    if opt(flags,'f'):
        for j,(_,x) in reversed(list(enumerate(pf))):
            r.insert(min(len(r),opt(flags,'h')+j*opt(flags,'f')),x)
    else:
        for i,x in pf:r.insert(i,x)
    return m[1]+'\n'.join(r)+'\n'

def batch(s,sym,flags):
    for side in (0,1):
        name=sym+str(side)
        def part(k):return s.split('\n'+name+k+':\n')[1].split(' ret\n')[0]
        x,y=part(''),part('r')
        begin=x.index(' mov eax,8')
        assert y[:begin]==x[:begin]
        def main(z,rev):
            t=z[begin:z.index(' pop rbx')]
            return t+f' add rdi,2048\n sub rsi,{14336 if rev else 1792}\n mov rdx,rsi\n sub r8,16776704\n sub r9,1280\n'
        print('.text\n.p2align 6\n.global '+name+'\n'+name+':')
        print(x[:begin]+'7:\n'+main(x,False)+main(y,True)+' cmp rdi,[rsp+64]\n jne 7b')
        print(y[y.index(' pop rbx'):]+' ret')
    defs.append(f'extern "C" Batch {sym}0,{sym}1;')

def variant(label,name):
    if label=='ref':return 'Original'
    flags=label.split('_')
    pad=opt(flags,'p')
    pitch=524288+64*pad
    group=opt(flags,'g',1)
    wide='wide' in flags
    diag=not wide and bool(set(flags)&{'hot','nost','hotkey','hotin','tight'} or group!=1)
    nt='nt' in flags
    assert 0<=pad<=128 and group in [1,2,4,8,16,32]
    sym=name+'_'
    s=kernels.replace('rot_v0_',sym)
    if opt(flags,'s') or opt(flags,'a') or opt(flags,'f'):
        s,n=re.subn(r'(^[45]:\n)(.*?)(?= add rdx,64\n)',lambda m:terminal(m,flags),s,flags=re.M|re.S)
        assert n==8
    if 'hot' in flags:pitch=0
    if 'tight' in flags:pitch=512
    s=s.replace(' add r8,524288',f' add r8,{pitch}')
    if 'nost' in flags:s=re.sub(r' vmovdqa64 \[r8.*\n','',s)
    if nt:s=s.replace(' vmovdqa64 [r8',' vmovntdq [r8')
    if 'nop' in flags:s=re.sub(r' prefetchw .*\n','',s)
    if 't0' in flags:s=s.replace('prefetchw','prefetcht0')
    if 't1' in flags:s=s.replace('prefetchw','prefetcht1')
    if 'hotkey' in flags:s=s.replace(' add rcx,128','')
    if 'hotin' in flags:s=s.replace(' add rdi,2048','')
    if wide:s=interleave(s,sym,group)
    elif group>1:
        assert group==32 and pitch==512
        s=re.sub(r'(prefetch\w+ \[r8.*)\+512\]',rf'\g<1>+{512*opt(flags,"d",4)}]',s)
    if opt(flags,'b'):
        s=re.sub(r'(prefetch\w+ \[r8[^\]]*)\+512\]',rf'\g<1>+{opt(flags,"b")*512}]',s)
    if opt(flags,'l'):s=lead(s,opt(flags,'l'),pitch)
    if 'it' in flags:s=s.replace('prefetcht0 [rdi','prefetcht1 [rdi')
    if opt(flags,'i'):
        s=re.sub(r'(prefetcht. \[rdi\+)(\d+)',lambda m:m[1]+str(int(m[2])-6144+512*opt(flags,'i')),s)
    if opt(flags,'k'):
        key='prefetcht1' if 'kt' in flags else 'prefetcht0'
        pf='\n'.join(f' {key} [rcx+{128*opt(flags,"k")+i*64}]' for i in range(2))
        s=s.replace(' add rcx,128',pf+'\n add rcx,128')
    if opt(flags,'mix'):
        def change(m):
            k=['','r11','r12','r13','r14','r15','rbp','rbx'].index(m[1] or '')
            return m[0].replace('prefetcht1','prefetchw') if (1<<k)&opt(flags,'mix') else m[0]
        s=re.sub(r'prefetcht1 \[r8(?:\+(\w+))?\+\d+\]',change,s)
    if opt(flags,'second'):
        what='prefetcht0' if 'warm' in flags else 'prefetchw'
        def both(m):
            addr=m[1]
            return m[0]+'\n '+what+' '+addr
        s=re.sub(r'prefetcht1 (\[r8[^\]]*)\+\d+\]',lambda m:m[0]+f'\n {what} {m[1]}+{512*(opt(flags,"second")-1)}]',s)
    skew=opt(flags,'x')
    if skew:
        assert skew in (2,4,8,16) and not (wide or pad or diag or opt(flags,'l'))
        s=s.replace(' mov rax,[rsp+8]',' mov eax,[rsp+8]')
        s=s.replace('6:\n',f'6:\n add r8,{512*skew}\n cmp eax,DWORD PTR [rsp+60]\n jne 9f\n sub r8,65536\n9:\n')
        tail=src[src.index('.global rot_end'):src.index('.size rot_end')]+'.size rot_end, .-rot_end\n'
        tail=tail.replace(' mov r9d,4',' mov r10d,32\n mov r9d,4')
        # Both final blocks wrap after their first group of four.
        tail=tail.replace(' add rdx,rcx',f' add rdx,rcx\n dec r10d\n test r10d,3\n jnz 9f\n add rdx,{512*skew}\n cmp r10d,28\n jne 9f\n sub rdx,65536\n9:')
        print('.text\n.p2align 6\n'+tail.replace('rot_end',sym+'tail'))
        defs.append(f'extern "C" decltype(drive_emit) {sym}tail;')
    scan='rot_scan'
    if wide:scan=sym+'scan'
    if pad:
        assert not diag
        scan=sym+'scan'
        b=inner.replace('rot_scan',scan).replace('524288',str(pitch)).replace('16777216',str(32*pitch))
        print('.text\n.p2align 6\n'+b)
        defs.append(f'extern "C" Hand {scan};')
    if 'batch' in flags:
        assert not (diag or pad or wide or skew or nt)
        batch(s,sym,flags)
        defs.append(f'using {name}=Batches<{sym}0,{sym}1>;')
        return name
    print(s)
    defs.append(f'extern "C" Rotating {sym}0,{sym}0r,{sym}1,{sym}1r;')
    more=','+sym+'tail,true' if wide else ''
    if skew:more=','+sym+f'tail,false,{skew}'
    defs.append(f'using {name}=Streams<{sym}0,{sym}0r,{sym}1,{sym}1r,{scan},{pitch},{group},{str(diag).lower()},{str(nt).lower()}{more}>;')
    return name

if sys.argv[1]=='release':
    variant(sys.argv[2],'output')
    print('.section .note.GNU-stack,"",@progbits')
    sys.exit(0)
for i,label in enumerate(sys.argv[1:]):
    name=variant(label,f'S{i}')
    cases.append(f'case {i}:return run<{name}>(c,counts,setup);')
defs.append(f'constexpr int nc={len(cases)};\nconst char* names[]={{'+','.join('"'+x+'"' for x in sys.argv[1:])+'};')
Path('variants.h').write_text('\n'.join(defs)+'\n')
Path('cases.inc').write_text('\n'.join(cases)+'\n')
print('.section .note.GNU-stack,"",@progbits')
