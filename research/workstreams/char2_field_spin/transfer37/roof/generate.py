"""Materialize the high-coset ALU witness and pressure-tied alternatives."""
from frontier import circuit,schedule,verify
from pathlib import Path
from random import Random
ops,outputs=circuit()
coeffs={c:25+i for i,c in enumerate([83,200,197,82,68,53,35])}
def materialize(name,slots):
    text=Path('linear.S').read_text().split('prefix 32,')[0]
    body=['.p2align 6','.globl parity32','.type parity32,@function',
          'parity32:','mov ecx,64','mov eax,8']
    for c,r in coeffs.items():body.append(f'vpbroadcastq zmm{r}, [rdx+{8*c}]')
    body+=['.p2align 5','1:']
    for i in range(16):body.append(f'vmovdqa64 zmm{i},[rdi+{i*128}]')
    def emit(t,op,dst,src):
        if op.coeff:
            c=op.coeff
            mat=f'zmm{coeffs[c]}' if c in coeffs else f'QWORD PTR [rdx+{8*c}]{{1to8}}'
            body.append(f'vgf2p8affineqb zmm{dst},zmm{src[0]},{mat},0')
        elif len(src)==3:
            assert dst==src[0]
            body.append(f'vpternlogd zmm{dst},zmm{src[1]},zmm{src[2]},0x96')
        else:body.append(f'vpxord zmm{dst},zmm{src[0]},zmm{src[1]}')
    cycles,peak,_,regs=verify(ops,outputs,slots,emit)
    assert cycles==44 and peak<=25
    for i,r in enumerate(regs):body.append(f'vmovdqa64 [rsi+{i*128}],zmm{r}')
    body+=['add rdi,rcx','add rsi,rcx','xor ecx,0x780','dec eax','jnz 1b',
           'ret','.size parity32,.-parity32','.section .note.GNU-stack,"",@progbits']
    Path(name+'.S').write_text(text+'\n'.join(body)+'\n')

found={}
for seed in range(-1,512):
    rand=Random(seed)
    slots,_=schedule(ops,None if seed==-1 else {i:rand.random() for i in ops})
    cycles,peak,_,_=verify(ops,outputs,slots)
    if cycles==44 and peak<=25 and peak not in found:
        found[peak]=seed
        materialize('wave'+str(peak),slots)
print('ALU cycles 44, data peak to seed',found)
