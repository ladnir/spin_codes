"""Sequential control. 32+9 or 64+10 read lines per 64 written lines.
The first 32 or 64 data lines are used in the output, auxiliary loads
remain independent. Hints target only the payload. Pointers include a guard.
"""
from pathlib import Path
src=['.intel_syntax noprefix','.text']
h=[]
for mode,lead in [('base',0),('near',4096),('far',16384)]:
    for side,read,extra in [('A',32,9),('B',64,10)]:
        name=side+mode
        h.append(f'extern "C" void {name}(const void*,const void*,void*);')
        src.extend(['.p2align 6','.globl '+name,'.type '+name+',@function',name+':',
                    'mov eax,8192','.p2align 5','1:'])
        for j in range(8):
            a=read//8
            if lead:
                for k in range(j*a,j*a+a):
                    src.append(f'prefetcht1 [rdi+{lead+64*k}]')
            for k in range(j*extra//8,(j+1)*extra//8):
                src.append(f'vmovdqu64 zmm{16+k},[rsi+{64*k}]')
            for k in range(j*a,j*a+a):
                src.append(f'vmovdqa64 zmm{k%16},[rdi+{64*k}]')
            for k in range(8):
                src.append(f'vmovntdq [rdx+{64*(8*j+k)}],zmm{(a*j+k%a)%16}')
        src.extend([f'add rdi,{read*64}',f'add rsi,{extra*64}','add rdx,4096','dec eax','jnz 1b','ret','.size '+name+',.-'+name])
src.append('.section .note.GNU-stack,"",@progbits')
Path('pair.S').write_text('\n'.join(src)+'\n')
Path('pair.h').write_text('\n'.join(h)+'\n')
