"""Emit ZMM read and traffic controls, no data-dependent branches."""
from pathlib import Path
src=['.intel_syntax noprefix','.text']
header=[]
def emit(name,r,w,mode='nt',lead=0,group=4):
    # ABI src,dst,rounds. Packed schedule reads r lines, writes w.
    n=name
    header.append(f'extern "C" void {n}(const void*,void*,size_t);')
    src.extend(['.p2align 6','.globl '+n,'.type '+n+',@function',n+':',
                'vpxord zmm31,zmm31,zmm31','.p2align 5','1:'])
    steps=(w or r)//group
    for k in range(steps):
        a,b=r*k//steps,r*(k+1)//steps
        if lead:
            for j in range(a,b):
                src.append(f'prefetcht1 [rdi+{lead+j*64}]')
        for j in range(a,b):
            src.append(f'vmovdqa64 zmm{j%24},[rdi+{j*64}]')
        if w:
            for j in range(k*group,(k+1)*group):
                op='vmovntdq' if mode=='nt' else 'vmovdqa64'
                src.append(f'{op} [rsi+{j*64}],zmm31')
    if r:src.append(f'add rdi,{r*64}')
    if w:src.append(f'add rsi,{w*64}')
    src.extend(['dec rdx','jnz 1b','ret','.size '+n+',.-'+n])
emit('load16',16,0)
emit('hint16',16,0,lead=16384,group=8)
emit('write16',0,16,'wb')
emit('nt16',0,16)
emit('copy16',16,16,'wb')
emit('hotOuter',70,64,'wb')
emit('hotInner',84,32,'wb')
for n,r in [('out',41),('in',74)]:
    for tag,d,g in [('plain',0,4),('burst',0,16),('h4',4096,8),('h16',16384,8),('h64',65536,8)]:
        emit(n+tag,r,64,'nt',d,g)
src.append('.section .note.GNU-stack,"",@progbits')
Path('band.S').write_text('\n'.join(src)+'\n')
Path('band.h').write_text('\n'.join(header)+'\n')
