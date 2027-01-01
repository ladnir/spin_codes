"""Same timed copy as paired.py with a circular live window of two or three packets.
Preload the first block, then load one future packet after storing an old one.
"""
from pathlib import Path
src=['.intel_syntax noprefix','.text']
h=[]
for mode,depth in [('base',1),('near',2),('far',3)]:
    for side,read,extra in [('A',32,9),('B',64,10)]:
        name=side+mode
        h.append(f'extern "C" void {name}(const void*,const void*,void*);')
        src.extend(['.p2align 6','.globl '+name,'.type '+name+',@function',name+':'])
        a=read//8
        def load(j,slot):
            for k in range(j*extra//8,(j+1)*extra//8):
                src.append(f'vmovdqu64 zmm{slot*a},[rsi+{64*k}]')
            for k in range(a):
                src.append(f'vmovdqa64 zmm{a*slot+k},[rdi+{64*(j*a+k)}]')
        def store(j,slot):
            for k in range(8):
                src.append(f'vmovntdq [rdx+{64*(8*j+k)}],zmm{a*slot+k%a}')
        for j in range(depth):load(j,j)
        src+=['mov eax,8191','.p2align 5','1:']
        # Keep the same register mapping at every back edge. In a 3-deep
        # window, eight packets are not divisible by three. Slot 3 is spare.
        # The implementation below maps the slot by position mod eight.
        for j in range(8):
            # Select one of four slots for depth 3. At most 3 are live.
            slots=depth if depth!=3 else 4
            store(j,j%slots)
            if j+depth==8:src.extend([f'add rdi,{read*64}',f'add rsi,{extra*64}'])
            load((j+depth)%8,(j+depth)%slots)
        src.extend(['add rdx,4096','dec eax','jnz 1b'])
        for j in range(8):
            store(j,j%slots)
            if j+depth<8:load(j+depth,(j+depth)%slots)
        src.extend(['ret','.size '+name+',.-'+name])
src.append('.section .note.GNU-stack,"",@progbits')
Path('ring.S').write_text('\n'.join(src)+'\n')
assert Path('pair.h').read_text()=='\n'.join(h)+'\n'
