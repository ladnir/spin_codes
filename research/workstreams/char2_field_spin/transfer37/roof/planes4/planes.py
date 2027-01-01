"""Emit four-plane AVX-512/GFNI kernels. Each 128-bit lane is one plane."""
from pathlib import Path
import re
def mixer():
    s=Path('../final/outer_mix_nt_1_128.S').read_text()
    # Each scalar key now applies to every lane. Preserve the plan's stride-4 key layout.
    s='.intel_syntax noprefix\n.text\n'+s[s.index('.macro mul2'):]
    s=s.replace('mix_nt_1_128','mix4')
    out=[]
    k=0
    for x in s.splitlines():
        if 'LmixMasks' in x or 'vbroadcasti32x4' in x or 'vpbroadcastd' in x:continue
        if 'expand2 ' in x:
            regs=re.findall('zmm[0-9]+',x)
            for side in range(2):out.append(f'vpbroadcastb {regs[side]},BYTE PTR [rcx+{4*k+36*side}]')
            k+=1
        elif 'Peak 18 nodes' not in x and '6 expanded keys' not in x:out.append(x)
    assert k==9
    return '\n'.join(out)+'\n'
def routed_mix():
    t=mixer()
    code=['.text']
    n=0
    for s in t[t.index('.p2align 6\n.globl'):].splitlines():
        if 'lea rax' in s or 'lea r10' in s:continue
        if 'vmovntdq' in s:
            if n%4==0:
                for j,g in enumerate(['eax','r10d','r11d','ebp']):
                    code.append(f'mov {g},DWORD PTR [rdx+{4*(n+j)}]')
            addr=['rax','r10','r11','rbp'][n%4]
            code.append('vmovntdq [rsi+'+addr+'],'+s.split(',')[1])
            n+=1
        elif 'lea rsi' in s:code.append('add rdx,32')
        elif 'mix4:' in s:code.extend([s,'push rbp'])
        elif s.strip()=='ret':code.extend(['pop rbp','ret'])
        else:code.append(s)
    assert n==8
    return '\n'.join(code).replace('mix4','routed4').replace('.LmixPair','.LroutedPair')+'\n'
def direct():
    text=Path('../final/gen_p3.S').read_text().replace('p3_', 'direct_')
    def gather(m):
        r,off=map(int,m.groups())
        return '\n'.join([f'vmovdqa32 xmm{r},[rdi+{off}]']+[
            f'vinserti32x4 zmm{r},zmm{r},[rdi+{off+(lane<<24)}],{lane}' for lane in range(1,4)])
    code,n=re.subn(r'vmovdqa64 zmm(\d+),\[rdi\+(\d+)\]',gather,text)
    assert n==32
    return code
def scan(name,layout='tile',pref=1,early=0):
    code=[]
    def emit(*ls):code.extend(ls)
    def z(i):return f'zmm{i}'
    def xor(d,a,b):emit(f'vpxord {z(d)},{z(a)},{z(b)}')
    def add(d,a):xor(d,d,a)
    def tern(d,a,b):emit(f'vpternlogd {z(d)},{z(a)},{z(b)},0x96')
    def aff(d,a,l,p):
        assert p>=1<<l
        emit(f'vgf2p8affineqb {z(d)},{z(a)},QWORD PTR [r9+{8*(32*l+p)}]{{1to8}},0')
    def route(i,hint=False):
        if pref=='seq':
            assert not hint
            for j in range(4):emit(f'vmovdqa64 {z(20+j)},[rdi+{(i+j)*64}]')
            return
        for j,reg in enumerate(('eax','ebx','r14d','r15d')):
            emit(f'movzx {reg},WORD PTR [rdx+{2*(i+j)}]')
        for j,reg in enumerate(('rax','rbx','r14','r15')):
            addr=f'[rdi+{reg}*8]'
            emit('prefetcht0 '+addr if hint else f'vmovdqa64 {z(20+j)},{addr}')
    def store(v,i):
        j=4*(i%16)+i//16
        if layout in ('tile','stagger'):emit(f'vmovdqa64 [r13+{64*i}],{z(v)}')
        if layout=='last':
            if i<48:emit(f'vmovdqa64 [r13+{64*i}],{z(v)}')
            else:
                # Final 16 outputs drain the earlier 48 in native order.
                o=i-48
                emit(f'vmovdqa64 zmm28,[r13+{64*o}]',f'vmovdqa64 zmm29,[r13+{64*(16+o)}]',
                     'vshufi32x4 zmm30,zmm28,zmm29,68','vshufi32x4 zmm28,zmm28,zmm29,238',
                     f'vmovdqa64 zmm29,[r13+{64*(32+o)}]',
                     f'vshufi32x4 zmm31,zmm29,{z(v)},68',f'vshufi32x4 zmm29,zmm29,{z(v)},238',
                     f'vshufi32x4 {z(v)},zmm30,zmm31,136','vshufi32x4 zmm30,zmm30,zmm31,221',
                     'vshufi32x4 zmm31,zmm28,zmm29,136','vshufi32x4 zmm28,zmm28,zmm29,221')
                for lane,r in enumerate([v,30,31,28]):
                    emit(f'vmovntdq [rsi+{lane*(1<<25)+64*o}],{z(r)}')
        if layout=='packed':emit(f'vmovntdq [rsi+{64*j}],{z(v)}')
        if layout=='linear':emit(f'vmovntdq [rsi+{64*i}],{z(v)}')
        if layout=='extract':
            for lane in range(4):
                emit(f'vextracti32x4 XMMWORD PTR [rsi+{lane*(1<<25)+16*j}],{z(v)},{lane}')
    def transpose(start=0,end=16):
        for j in range(start,end):
            for k in range(4):emit(f'vmovdqa64 {z(16+k)},[r13+{(16*k+j)*64}]')
            for k in range(4):
                a=16+(k&2)
                emit(f'vshufi32x4 {z(20+k)},{z(a)},{z(a+1)},{[68,238][k%2]}')
            for k in range(4):
                a=20+k//2
                emit(f'vshufi32x4 {z(24+k)},{z(a)},{z(a+2)},{[136,221][k%2]}')
            for k in range(4):emit(f'vmovntdq [rsi+{k*(1<<25)+64*j}],{z(24+k)}')
    def coset(b,j):
        # q=z0..15, feedback=z16..19, x=z20..23, y=z24..27.
        # The 4-point butterflies are performed separately on each 16-point group.
        i=4*b+j
        if pref=='seq' and early:
            for t in range(4):emit(f'prefetcht1 [r12+{(i+t)*64}]')
        if pref=='indexed':
            for t,reg in enumerate(('eax','ebx','r14d','r15d')):
                emit(f'movzx {reg},WORD PTR [rbp+{2*(i+t)}]')
            for reg in ('rax','rbx','r14','r15'):emit(f'prefetcht1 [r12+{reg}*8]')
        if pref==1:
            for t in reversed(range(4)):emit(f'prefetcht1 [r12+{(i+t)*64}]')
        if pref==1 and early and i+early<64:route(i+early,True)
        route(i)
        if not j:
            xor(24,b,20)
            xor(25,b,b+1);add(25,21)
            xor(26,b,b+2)
            xor(27,b+1,b+3)
            aff(28,27,0,2)
            add(26,28);add(27,26);add(26,22);add(27,23)
        else:
            for k in range(2):aff(24+k,b+k+2,1,j)
            for k in range(2):add(24+k,b+k)
            for k in range(2):xor(26+k,24+k,b+2+k)
            aff(28,25,0,j);aff(29,27,0,j+2)
            add(24,28);add(26,29)
            tern(25,24,21);tern(27,26,23)
            add(24,20);add(26,22)
        for k in range(4):store(24+k,i+k)
        # Forward transpose applied to original X, interleaved with accumulation.
        add(20,21);add(22,23)
        if j:aff(28,20,0,j)
        aff(29,22,0,j+2)
        if j:add(21,28)
        add(23,29);add(20,22);add(21,23)
        if j:
            aff(28,20,1,j);aff(29,21,1,j)
            add(16,20);add(17,21)
            tern(18,22,28);tern(19,23,29)
        else:
            for k in range(4):xor(16+k,b+k,20+k)
    def diag(b,post):
        for k in range(4):emit(f'vpbroadcastb {z(24+k)},BYTE PTR [rcx+{16*post+b+k}]')
        for k in range(4):emit(f'vgf2p8mulb {z(b+k)},{z((b if post else 16)+k)},{z(24+k)}')
    def stage(l,inverse):
        h=1<<l
        pairs=[(i,i+h,(0 if inverse else 16)+i//(2*h)*(2*h)) for i in range(16) if not i&h]
        if inverse:
            for a,b,p in pairs:add(b,a)
        for i,(a,b,p) in enumerate(pairs):
            if p:aff(16+i,b,l,p)
        for i,(a,b,p) in enumerate(pairs):
            if p:add(a,16+i)
        if not inverse:
            for a,b,p in pairs:add(b,a)
    emit('.p2align 6',f'.globl {name}',f'.type {name},@function',name+':',
         'push rbx','push r12','push r13','push r14','push r15','mov r13,[rsp+48]','lea r11,[rdx+4194304]')
    if pref=='indexed':emit('push rbp')
    for j in range(16):xor(j,j,j)
    emit(f'.Lregion{name}:','lea r10,[rdx+16384]','lea r12,[rdi+r8]','cmp r10,r11','cmove r12,rdi',
         '.p2align 6',f'.Lstep{name}:')
    if pref=='indexed':
        emit(f'lea rbp,[rdx+{128*early}]','cmp rbp,r11','cmovae rbp,rdx',
             'lea r12,[rdi+r8]','cmp rbp,r10','cmovb r12,rdi')
    if pref=='seq' and early:
        emit(f'lea r12,[rdi+{4096*early}]',f'lea rax,[rdx+{128*early}]','cmp rax,r11','cmovae r12,rdi')
    for b in range(0,16,4):
        for j in range(0,16,4):coset(b,j)
        diag(b,0)
    def drain(j):
        if layout=='stagger':transpose(j,j+2)
    for l in range(3):
        drain(2*l)
        stage(l,True)
    drain(6)
    for k in range(8):xor(16+k,k,k+8)
    for k in range(8):aff(16+k,16+k,3,16)
    for k in range(8):add(k,16+k);add(k+8,16+k)
    for l in (2,1,0):
        drain(12-2*l)
        stage(l,False)
    drain(14)
    for b in range(0,16,4):diag(b,1)
    if layout=='tile':transpose()
    emit('add r12,4096','add rdx,128','add rcx,32',f'add rsi,{4096 if layout in ("packed","linear") else 1024}',
         'cmp rdx,r10',f'jne .Lstep{name}','add rdi,r8','cmp rdx,r11',f'jne .Lregion{name}',
         'sfence','pop r15','pop r14','pop r13','pop r12','pop rbx','ret',f'.size {name},.-{name}')
    text='\n'.join(code)+'\n'
    if pref=='seq':
        text=text.replace('add r12,4096','add rdi,4096').replace('add rdi,r8\n','')
    if pref=='indexed':
        text=text.replace('add r12,4096\n','').replace('pop r15','pop rbp\npop r15')
    return text

variants=[('tile',1,0),('packed',1,0),('extract',1,0),('tile',0,0),('tile',1,16),('tile',1,32)]
variants.extend([('tile','seq',n) for n in (0,1,2,4,8,16)])
variants.extend([('tile','indexed',n) for n in (2,4,8,16,32,64)])
variants.extend([('last','seq',2),('stagger','seq',2),('packed','seq',2),('last',1,0)])
variants.extend([('linear','seq',2),('linear',1,0)])
Path('planes.S').write_text(direct()+mixer()+routed_mix()+'.text\n'+''.join(scan('quad'+str(i),*v) for i,v in enumerate(variants)))
Path('scan.h').write_text(''.join(f'extern "C" Quad quad{i};\n' for i in range(len(variants))))
