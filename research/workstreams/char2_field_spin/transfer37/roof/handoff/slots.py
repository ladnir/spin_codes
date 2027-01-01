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
        offsets={'rbx':0,'r11':0}
        for j in range(8):
            inputs=[]
            read=[]
            writes=[]
            for i in ins:
                time+=1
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
                    pending[addr]=(phase,j,len(writes),time)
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
    print(idx,'512 ordered reads, 640 writes, min/max instruction distance',min(distances),max(distances))
for idx in range(1,6):check(idx)
