"""Generate low-pressure variants of the previously timed full assembly kernels."""
from pathlib import Path
import re,subprocess
from train import train
from schedule import insns,decode,graph
prefix,scan=train(0,0,0,1)
mix=Path('mix.S').read_text()
def store(name,s):
    Path('gen_'+name+'.S').write_text(s)
store('p0',prefix)
store('m0',mix)
store('s0',scan)
Path('seed.S').write_text(scan)
subprocess.run(['gcc','-c','seed.S','-o','seed.o'],check=True)

# Independent high nodes execute before low nodes. Their deferred XOR consumes the
# sibling before it is overwritten. One wave needs at most W product registers.
def wave(w,mem=False,binary=False):
    lines=['.intel_syntax noprefix','.text']
    for off,cs in [(0,[0,0,13,0,22,103,113,0,6,28,26,120,126,100,98]),
                   (32,[83,200,197,82,68,53,35,235,237,247,241,147,149,143,137])]:
        f=f'parity{off}'
        lines += ['.p2align 6',f'.globl {f}',f'.type {f},@function',f+':','mov eax,8','mov ecx,64']
        mats={}
        for c in cs[:7]:
            if c and not mem:
                mats[c]=f'zmm{24+len(mats)}'
                lines.append(f'vpbroadcastq {mats[c]},[rdx+{8*c}]')
        lines+=['.p2align 5','1:']+[f'vmovdqa64 zmm{i},[rdi+{128*i}]' for i in range(16)]
        for s in [8,4,2,1]:
            nodes=8//s
            pairs=[(b*2*s+j,j,b,cs[nodes-1+b]) for b in reversed(range(nodes)) for j in reversed(range(s))]
            for start in range(0,8,w):
                chunk=pairs[start:start+w]
                for k,(i,j,b,c) in enumerate(chunk):
                    if c:
                        mat=mats.get(c,f'QWORD PTR [rdx+{c*8}]{{1to8}}')
                        lines.append(f'vgf2p8affineqb zmm{16+k},zmm{i+s},{mat},0')
                for k,(i,j,b,c) in enumerate(chunk):
                    if b%2 and not binary:
                        assert c
                        lines.append(f'vpternlogd zmm{i},zmm{i-2*s},zmm{16+k},0x96')
                    else:
                        if b%2:lines.append(f'vpxord zmm{i},zmm{i},zmm{i-2*s}')
                        if c:lines.append(f'vpxord zmm{i},zmm{i},zmm{16+k}')
                for i,j,b,c in chunk:
                    if j>=s//2:lines.append(f'vpxord zmm{i+s},zmm{i+s},zmm{i}')
        lines+=[f'vmovdqa64 [rsi+{128*i}],zmm{i}' for i in range(16)]
        lines+=['add rdi,rcx','add rsi,rcx','xor ecx,0x780','dec eax','jnz 1b','ret',f'.size {f},.-{f}']
    return '\n'.join(lines+['.section .note.GNU-stack,"",@progbits',''])
for i,params in enumerate([(8,False),(4,False),(2,False),(4,True),(2,True),(2,False,True)],1):
    store(f'p{i}',wave(*params).replace('parity',f'p{i}_'))

# Finish the even and odd columns serially while retaining the second quartet.
# Compact variant uses 3 key reads per column. The scalar-key variant uses 9.
def serial(word=False,binary=False):
    a=mix[:mix.index('    vbroadcasti32x4 zmm18, [rcx]')]
    if word:
        a=re.sub(r'    vmovdqa64 zmm(29|30|31), .*\n','',a)
    out=[]
    for i in range(4):out.append(f'vgf2p8mulb zmm{i},zmm{9+i},zmm27')
    for i in range(4):out.append(f'vpxord zmm{i},zmm{i},[rdi+{i*2048}]')
    for i in range(4):out.append(f'vpxord zmm{9+i},zmm{9+i},zmm{i}')
    out.append('lea r10,[rsi+rdx*4]')
    for col in range(2):
        a0,b,c,d=[f'zmm{i+9*col}' for i in range(4)]
        dest=['zmm6','zmm5','zmm4','zmm7',b,a0,'zmm8',d,c]
        out += [f'vpxord zmm4,{a0},{c}',f'vpxord zmm5,{b},{d}','vpxord zmm6,zmm4,zmm5']
        for g in range(3):
            if g==1:out.append(f'vpxord zmm7,{a0},{b}')
            if g==2:out.append(f'vpxord zmm8,{c},{d}')
            for k in range(3):
                j=3*g+k
                addr=36*col+4*j
                if word:
                    out.append(f'vpbroadcastd zmm{18+k},[rcx+{addr}]')
                elif j in [0,4,8]:
                    op='vpbroadcastd' if j==8 else 'vbroadcasti32x4'
                    out.append(f'{op} zmm21,[rcx+{addr}]')
                out.append(f'vpshufb zmm{18+k},zmm{18+k if word else 21},zmm{28 if word else 28+j%4}')
            for k in range(3):
                reg=dest[3*g+k]
                out.append(f'vgf2p8mulb {reg},{reg},zmm{18+k}')
            if g==0:out+=['vpxord zmm5,zmm5,zmm6','vpxord zmm4,zmm4,zmm6']
        for reg,x,y in [(d,8,5),(c,8,4),(b,7,5),(a0,7,4)]:
            if binary:out += [f'vpxord {reg},{reg},zmm{x}',f'vpxord {reg},{reg},zmm{y}']
            else:out.append(f'vpternlogd {reg},zmm{x},zmm{y},0x96')
        for reg,index in zip([d,c,b,a0],['','+rdx','+rdx*2','+rax']):
            out.append(f'vmovntdq [{"r10" if col else "rsi"}{index}],{reg}')
    return a+'\n'.join(out+['add rdi,128','add rcx,72','add r8d,2',''])+mix[mix.index('    lea rsi, [rsi+rdx*8]'):]
for i,params in enumerate([(False,False),(True,False),(False,True)],1):
    store(f'm{i}',serial(*params).replace('mixAsm',f'm{i}'))

lines=insns()
ops=list(map(decode,lines))
deps=graph(ops)
def ordered(weight):
    # Score actual last-use events, counting RMW as simultaneous death and birth.
    # Preserve all physical dependencies including scalar route and store order.
    later={}
    death=[0]*len(ops)
    for i,(rd,wr,kind,lat) in enumerate(ops):
        for r in rd:later[r]=i
        for r in wr:
            if r in later and r.startswith('zmm'):death[later[r]]+=1
            later.pop(r,None)
    done=set();queue=list(range(len(ops))); order=[]
    while queue:
        i=min((i for i in queue if deps[i].keys()<=done),
              key=lambda j:j+weight*(int(ops[j][2] not in 'SR')-death[j]))
        order.append(i);done.add(i);queue.remove(i)
    return [lines[i] for i in order]

def scanvar(fixed=False,refresh=False,late=False,split=False,weight=0,reload=False):
    a=scan[:scan.index('    route4 0, 0, 8,9,10,11')]
    b=scan[scan.index('    cmp rdx, r10'):]
    if fixed:a=re.sub(r'    vmovdqa64 zmm(2[2-9]|30), .*\n','',a)
    body=[]
    source=ordered(weight) if weight else lines
    if late:
        # Defer every matrix load until its first use, keeping all subsequent uses.
        pending={}
        revised=[]
        for l in source:
            if l.startswith('vmovdqa64 ') and '[r9' in l:
                pending[l.split()[1].split(',')[0]]=l
                continue
            rd,wr,_,_=decode(l)
            for r in sorted(rd):
                if r in pending:revised.append(pending.pop(r))
            assert not wr.intersection(pending)
            revised.append(l)
        assert not pending
        source=revised
    matrices={}
    for l in source:
        rd,wr,_,_=decode(l)
        if l.startswith('vmovdqa64 ') and '[r9' in l and refresh:
            matrices[next(iter(wr))]=l.split(',',1)[1]
            continue
        if l.startswith('vgf2p8affineqb '):
            pre,m,imm=l.rsplit(',',2)
            n=int(m[3:])
            if n>=22 and fixed:
                m=f'QWORD PTR [r9+{64*(n-22)}]{{1to8}}'
                if reload:
                    # The original matrix registers are dead except during each multiply.
                    body.append(f'vpbroadcastq zmm{n},QWORD PTR [r9+{64*(n-22)}]')
                    m=f'zmm{n}'
            elif m in matrices:m=matrices[m]
            l=','.join([pre,m,imm])
        for r in wr:matrices.pop(r,None)
        if split and l.startswith('vpternlogd '):
            dst,x,y,imm=l.split()[1].split(',')
            assert imm=='0x96' and dst!=y
            body += [f'vpxord {dst},{dst},{x}',f'vpxord {dst},{dst},{y}']
        else:body.append(l)
    body+=['add r13,1024','add rdx,128','add rcx,32','add rsi,1024']
    return a+'\n'.join(body)+'\n'+b

for i,cfg in enumerate([
 {},dict(late=True),dict(fixed=True),dict(refresh=True),dict(fixed=True,refresh=True),
 dict(weight=24),dict(weight=120),dict(weight=48,late=True),
 dict(weight=48,fixed=True,late=True),dict(fixed=True,reload=True),
 dict(fixed=True,late=True,split=True),dict(split=True,weight=24),
 dict(fixed=True,refresh=True,weight=120),dict(fixed=True,late=True)
],1):
    store(f's{i}',scanvar(**cfg).replace('scanAsm',f's{i}'))

# The inverse size-eight stage maps (a,b) to (a+t*(a+b), a+b).
# A single swap plus b+(t+1)*(a+b) eliminates four vector destinations.
def swap():
    global lines,ops,deps
    text=scan.replace('[r9+13*64]','[r9+19*64]')
    a=text.index('    vshufi32x4 zmm4, zmm0, zmm0, 0xa0')
    b=text.index('    vpxord zmm0, zmm0, zmm4',a)
    text=text[:a]+''.join(f'    vshufi32x4 zmm{i+4}, zmm{i}, zmm{i}, 0xb1\n' for i in range(4))+text[b:]
    Path('seed.S').write_text(text)
    subprocess.run(['gcc','-c','seed.S','-o','seed.o'],check=True)
    lines=insns()
    ops=list(map(decode,lines))
    deps=graph(ops)
if Path('combine.in').exists():
    swap()
    for i,cfg in enumerate([dict(weight=120),dict(weight=48,late=True),
            dict(fixed=True,refresh=True,weight=120),dict(fixed=True,late=True,weight=48),
            dict(weight=65,refresh=True),dict(weight=16,late=True)],15):
        store(f's{i}',scanvar(**cfg).replace('scanAsm',f's{i}'))
# Names in the experiment table map to fully linked, compile-time calls.
variants=[(0,0,0)]+[(k,0,0) for k in range(1,7)]+[(0,k,0) for k in range(1,4)]
variants += [(0,0,k) for k in range(1,15)]
def bind(variants):
    text=[]
    for id,(p,m,s) in enumerate(variants):
        name='parity' if not p else f'p{p}_'
        mixer=f'm{m}' if m else 'mixAsm'
        inner=f's{s}' if s else 'scanAsm'
        text.append(f'KERNEL({id},{name}0,{name}32,{mixer},{inner})')
    Path('map.inc').write_text('\n'.join(text)+'\n')
    Path('cases.inc').write_text('\n'.join(f'GO({i});' for i in range(len(variants)))+'\n')
if Path('combine.in').exists():
    variants.extend(tuple(map(int,line.split())) for line in Path('combine.in').read_text().splitlines())
bind(variants)
