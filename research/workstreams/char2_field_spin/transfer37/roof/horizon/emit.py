"""K=2^20 only. Derive the hand-scheduled scan from the pinned ID 3 assembly."""
from pathlib import Path
import re,sys
from plans import plans
src=Path('../final/gen_j3.S').read_text()
row=16384
stride=133504
def kernel(d=1,r=1,policy='t1',pos=0,style='back',extra=0):
    if (d,r,policy,pos,style,extra)==(1,1,'t1',0,'back',0):return src
    assert 1<=d<=4 and 0<=r<=512
    a=src.index('    lea r10, [rdx+r8]')
    b=src.index('sub r10,128',a)
    # Constant r8 displacement for all epochs in a region. On the tail
    # alias the current row, including the peeled epoch.
    start=f'''    lea r10,[rdx+16384]
    lea r13,[rdi+{stride*d}]
    lea rax,[rdx+{row*d}]
    cmp rax,r11
    cmovae r13,rdi
    mov r8d,{128*r}
    xor ebx,ebx
    lea rax,[r10+{128*r}]
    cmp rax,r11
    cmova r8,rbx
'''
    # Assign disjoint 64-byte lanes to future regions. For the last few
    # regions move the base back so even the furthest lane is in bounds.
    horizon=[d]*16
    if style.startswith('mix'):
        _,far,count=style.split('.')
        for j in range(16):
            if j*int(count)//16!=(j+1)*int(count)//16:horizon[j]=int(far)
    if style.startswith('fan'):
        width=int(style[-1])
        horizon=[d+j%width for j in range(16)]
    delta=max(horizon)-d
    pilot=[]
    if style.startswith('pilot'):
        _,dist,n=style.split('.')
        delta=int(dist)-d
        assert 0<delta<=4-d
        pilot=[f'prefetcht1 [r13+{stride*delta+64*i}]' for i in range(0,16,16//int(n))]
    step=int(style[5:]) if style.startswith('shift') else 0
    if step:
        assert 0<step<128 and d<4
        delta=1
    assert min(horizon)==d and max(horizon)<=4
    if delta:
        start=start.replace(f'lea rax,[rdx+{row*d}]',f'lea rax,[rdx+{row*(d+delta)}]').replace(
            '    cmovae r13,rdi',f'    lea rbx,[rdi-{stride*delta}]\n    cmovae r13,rbx')
    assert start.splitlines()[0].strip()=='lea r10,[rdx+16384]'
    assert f'lea rax,[rdx+{row*(d+delta)}]' in start
    if step:
        # Compare before advancing the route pointer. Cross the 38-line
        # scratch pad once per row, preserving all four carry registers.
        start+=f'    add r13,{1024*step}\n    lea r12,[rdx+{128*(127-step)}]\n'
        for j in range(128):
            offset=1024*(step+j)+2432*(j>=128-step)
            assert offset//stride==(step+j)//128 and offset%stride==(step+j)%128*1024
    text=src[:a]+start+src[b:]
    for i in range(256):
        s=i+d if i+d+delta<256 else i-delta
        lead=r if (i+1)*128+r<=256*128 else 0
        assert 0<=s and s+delta<256
        assert ((i+1)*128+lead)*128<=row*256
    for label in ('.LscanBatch:', '.Llast:'):
        a=text.index(label)+len(label)+1
        b=text.index('add r13,1024',a)
        lines=text[a:b].splitlines()
        first=next(i for i,x in enumerate(lines) if not x.startswith('prefetcht1'))
        old=lines[:first]
        near=[x for x in old if '[rdx+' in x]
        scratch=[x for x in old if '[r13+' in x]
        assert len(scratch)==16 and len(near)==(2 if label=='.LscanBatch:' else 0)
        if delta and not step and not pilot:
            scratch=[f'prefetcht1 [r13+{(horizon[j]-d)*stride+j*64}]' for j in reversed(range(16))]
        body=lines[first:]
        if style=='front':scratch.reverse()
        if style=='zig':scratch=scratch[::2]+scratch[1::2]
        if style=='nta':scratch=[x.replace('t1','nta') for x in scratch]
        if style=='t2':scratch=[x.replace('t1','t2') for x in scratch]
        if style in ('t0','w'):scratch=[x.replace('t1',style) for x in scratch]
        if style.startswith('pull'):
            every=int(style[4:])
            scratch=[x if j%every else x.replace('prefetcht1 ','vmovdqu64 zmm30,') for j,x in enumerate(scratch)]
        if style.startswith('promote'):
            every=int(style[7:])
            scratch=[x if j%every else x.replace('t1','t0') for j,x in enumerate(scratch)]
        body=scratch+body
        def route(k):
            addr=f'[rdx+r8+{k}]'
            if policy=='read':return 'vmovdqu64 zmm30,'+addr
            return 'prefetch'+policy+' '+addr
        hints=[route(k) for k in (0,64)] if r else []
        if extra==1:body=near+body
        if extra==2:hints=hints[:1]
        if extra==3:hints.reverse()
        if pilot:body[160:160]=pilot
        if pos>=0:body[pos:pos]=hints
        else:
            for j,h in reversed(list(enumerate(hints))):body[-pos*j:-pos*j]=[h]
        text=text[:a]+'\n'.join(body)+'\n'+text[b:]
    if step:
        text=text.replace('    add rdi, r12','    add rdi, 133504')
        text=text.replace('add r13,1024','cmp rdx,r12\njne .Ladvance\nadd r13,2432\n.Ladvance:\nadd r13,1024',1)
    return text
suite=sys.argv[1]
configs=plans(suite)
assert 1<=len(configs)<=36 and configs[0]==()
mapping=[]
for i,cfg in enumerate(configs):
    asm=kernel(*cfg)
    assert i or asm==src
    # Original loads/field operations and all 64 destination records are fixed.
    def math(t):
        t=t.replace('    add rdi, 133504','    add rdi, r12')
        return [x for x in t.split('sub r10,128',1)[1].splitlines()
                if not x.startswith(('prefetch','vmovdqu64 zmm30,','cmp rdx,r12','jne .Ladvance','add r13,2432','.Ladvance:'))]
    assert math(asm)==math(src)
    if 'read' in cfg:assert 'zmm30' not in src.split('sub r10,128')[1]
    Path(f'gen_j{i}.S').write_text(asm.replace('joint3',f'joint{i}'))
    mapping.append(f'KERNEL({i},p3_0,p3_32,mix_input1_1_128,mix_nt_1_128,joint{i},4,38,1,128,0,2)')
    print(i,*cfg)
Path('map.inc').write_text('\n'.join(mapping)+'\n')
Path('cases.inc').write_text(''.join(f'GO({i});\n' for i in range(len(configs))))
v=Path('../final/verify.py').read_text()
Path('verify.py').write_text(re.sub(r'\[38, [^\]]+\]\[v\]', '38',v))
bench=Path('../final/bench.cpp').read_text().replace('lg>=13&&lg<=20','lg==20')
Path('bench.cpp').write_text(bench.replace('j=-3','j=-(planes==1?8:3)'))
