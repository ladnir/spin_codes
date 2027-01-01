"""Static schedules for the existing forward scan, keeping the math and route fixed."""
import sys,re
from pathlib import Path
from front import front
def make(name,d=1,style='head',last=10,carry=2,span=96,pad=38):
    front('s'+name,(0,0,0,last),carry,None,span)
    path=Path(f'gen_s{name}.S')
    text=path.read_text().replace('s'+name,name).replace('[r8*8+64]',f'[r8*8+{pad*64}]')
    if d!=1:
        old='    lea r13, [rdi+r12]\n    cmp r10, r11\n    cmove r13, rdi'
        assert old in text and 1<d<=8
        # r8 is the region size in route bytes. If a future region would
        # exceed the last one, point at the current one for this iteration.
        text=text.replace(old,f'''    imul r13,r12,{d}
    add r13,rdi
    imul rax,r8,{d}
    add rax,rdx
    cmp rax,r11
    cmovae r13,rdi''')
    def place(body):
        hints=body[:16]
        assert all(l.startswith('prefetcht1') for l in hints)
        raw=body[16:]
        if style=='off':return raw
        if style=='t2':return [l.replace('t1','t2') for l in hints]+raw
        if style=='half':return hints[::2]+raw
        if style=='back':return hints[::-1]+raw
        if style=='odd':return hints[::2]+hints[1::2]+raw
        if style.startswith('p'):
            i=int(style[1:])
            return raw[:i]+hints+raw[i:]
        if style.startswith('split'):
            i=int(style[5:])
            return hints[:8]+raw[:i]+hints[8:]+raw[i:]
        if style=='quad':
            for j in reversed(range(4)):raw[j*8:j*8]=hints[4*j:4*j+4]
            return raw
        assert style=='head'
        return hints+raw
    for label in ('.LscanBatch:','.Llast:'):
        a=text.index(label)+len(label)+1
        b=text.index('add r13,1024',a)
        text=text[:a]+'\n'.join(place(text[a:b].splitlines()))+'\n'+text[b:]
    return text

control=(1,'head',10,2,96)
def schedules(s):
    if s=='lead':
        return [(d,style,10,c,96) for d in (1,2,3,4) for c in (2,0,1)
                for style in ('head','p8','split16')][:30]+[(1,k,10,2,96) for k in ('t2','odd','off','back','half','head')]
    if s=='phase':
        return [(1,st,last,c,96) for st in ('head','p4','p16','p32','split8','quad')
                for last,c in ((10,2),(10,0),(0,2),(0,0),(7,1),(15,2))]
    from search import configs
    return configs(s)

suite=sys.argv[1]
configs=schedules(suite)
assert 1<=len(configs)<=36
pads=[];table=[]
for j,cfg in enumerate(configs):
    name=f'joint{j}'
    d,style,last,carry,span,*other=cfg
    pad=1 if suite=='cache' else 38
    pads.append(pad)
    t=make(name,d,style,last,carry,span,pad)
    if other:
        from search import adjust
        t=adjust(t,*other)
    if cfg==control:
        ref=Path(f'../tune/outer_scanPad{pad}.S').read_text().replace('scanPad'+str(pad),name)
        assert ref==t
    Path(f'gen_j{j}.S').write_text(t)
    pair='input1','nt'
    if suite=='cache':pair='cache1','wb'
    ma,mb=[f'mix_{m}_1_128' for m in pair]
    table.append(f'KERNEL({j},p3_0,p3_32,{ma},{mb},{name},4,{pad},1,128,0,2)')
    print(j,*cfg)
Path('map.inc').write_text('\n'.join(table)+'\n')
Path('cases.inc').write_text(''.join(f'GO({j});\n' for j in range(len(configs))))
Path('verify.py').write_text(Path('../pressure/verify.py').read_text().replace('k//128+4',f'k//128+4*{pads}[v]'))
