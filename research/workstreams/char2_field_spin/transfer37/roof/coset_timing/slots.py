"""Trace the linked finalists' tile addresses over prime + two steady blocks."""
from pathlib import Path
import re
import census as c
if not __debug__:raise RuntimeError('assertions required')
fs=dict(c.parse(Path('asm.txt').read_text()).values())
def check(idx):
    f=fs['produceTile'+str(idx)]
    prime,x,y,outer=c.loops(f)
    assert outer[0]<x[0]<y[0]<outer[1]
    pending={}
    distances=[]
    time=0
    for phase,(lo,hi) in enumerate([prime,x,y,x,y]):
        ins=f[lo:hi]
        assert any(i.op=='mov' and i.args=='ebp,0x8' for i in f[max(lo-15,0):lo])
        assert not any('rsp' in i.args or 'rbp' in i.args for i in ins)
        carried=[]
        if any(i.op=='cmove' and i.args=='r10,r13' for i in ins):
            seed=f[lo-14:lo]
            seed=[i for i in seed if i.op=='vmovdqu64' and '[r11' in i.args]
            assert len(seed)==4 and any(i.op=='cmp' and i.args=='ebp,0x1' for i in ins)
            carried=[int(i.args.split('+')[-1].split(']')[0],16) for i in seed]
            assert len([i for i in ins if i.op=='vmovdqu64' and '[r10' in i.args])==4
        offsets={'rbx':0,'r11':0}
        for j in range(8):
            inputs=[]
            read=[]
            writes=[]
            for addr in carried:
                a,b,d,t=pending.pop(addr)
                read.append((a,b,d))
                distances.append(time-t)
            carried=[]
            for i in ins:
                time+=1
                if i.op=='lea' and i.args.startswith('r10,[r11+'):
                    look=offsets['r11']+int(i.args.split('+')[-1].split(']')[0],16)
                if i.op=='cmove' and i.args=='r10,r13' and j==7:look=0
                if i.op=='vmovdqu64' and '[r10+' in i.args:
                    addr=look+int(i.args.split('+')[-1].split(']')[0],16)
                    assert 0<=addr<8192 and addr%64==0
                    if j<7:
                        assert addr in pending
                        carried.append(addr)
                step=re.fullmatch(r'(rbx|r11),(0x[0-9a-f]+)',i.args)
                if i.op=='add' and step:
                    offsets[step[1]]+=int(step[2],16)
                mem=re.search(r'ZMMWORD PTR \[(rbx|r11|r14)(?:\+(0x[0-9a-f]+))?\]',i.args)
                if not mem:continue
                base=mem[1]
                delta=int(mem[2] or '0',16)
                if base=='r14':
                    inputs.append(delta)
                    continue
                addr=offsets[base]+delta
                assert 0<=addr<8192 and addr%64==0
                if base=='rbx':
                    assert i.op=='vmovdqa64' and not mem.start()
                    assert addr not in pending
                    reg=int(i.args.split('zmm')[-1])
                    column=reg if not phase else [18,19,20,21,4,5,6,7,8,22,23,24,25,13,14,15].index(reg)
                    pending[addr]=(phase,j,column,time)
                    writes.append(addr)
                else:
                    assert i.op in ('vmovdqu64','vpxord')
                    a,b,d,t=pending.pop(addr)
                    read.append((a,b,d))
                    distances.append(time-t)
            assert sorted(inputs)==list(range(0,2048,128)) and len(writes)==16
            expect=[(phase-1,2*r+parity,2*j+k)
                    for k in range(2) for parity in (1,0) for r in range(4)]
            assert read==(expect if phase else [])
        assert len(pending)==128
    assert len(distances)==512
    print(idx,'512 ordered reads, 640 writes, min/max distance to consumption boundary',min(distances),max(distances))
for idx in range(1,len(Path('layout.txt').read_text().splitlines())):check(idx)
