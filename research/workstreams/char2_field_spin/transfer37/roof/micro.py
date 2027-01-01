"""Zen 4 GF256 extension of binary SPIN roof micro.py, same trial driver."""
from pathlib import Path
import random
ops={
 'af':'vgf2p8affineqb zmm{d}, zmm{d}, zmm30, 0',
 'ab':'vgf2p8affineqb zmm{d}, zmm{d}, QWORD PTR [rsi+{q}]{{1to8}}, 0',
 'mul':'vgf2p8mulb zmm{d}, zmm{d}, zmm30',
 'xor':'vpxord zmm{d}, zmm{d}, zmm31',
 'ter':'vpternlogd zmm{d}, zmm30, zmm31, 0x96',
 'shuf':'vshufi32x4 zmm{d}, zmm{d}, zmm31, 68',
 'byte':'vpshufb zmm{d}, zmm{d}, zmm31',
 'ins':'vinserti32x4 zmm{d}, zmm{d}, XMMWORD PTR [rsi+{i}], 1',
 'bcast':'vpbroadcastd zmm{d}, DWORD PTR [rsi+{q}]',
 'load':'vmovdqa64 zmm{d}, [rsi+{i}]',
 'store':'vmovdqa64 [rsi+{i}], zmm{d}'}
asm=['.intel_syntax noprefix','.text']
hdr=[];calls=[]
def add(name,ls,n=24):
    func='measure_'+name
    hdr.append('extern "C" void '+func+'(size_t,void*);')
    calls.append(f'    trial("{name}",{func},{len(ls)});')
    asm.extend(['.p2align 6','.globl '+func,func+':']+[f'vmovdqa64 zmm{j}, [rsi]' for j in range(32)]+['.p2align 6','1:'])
    for i,key in enumerate(ls):
        asm.append(ops[key].format(d=i%n,i=64*(i%128),q=8*(i%64)))
    asm.extend(['dec rdi','jnz 1b','vzeroupper','ret'])
for name in ops:
    add(name+'_thr',[name]*192)
    if name not in ['load','store','bcast']:add(name+'_lat',[name]*192,1)
for pair in ['af_mul','af_xor','mul_xor','af_byte','mul_byte','af_ins','mul_shuf','ins_byte','xor_byte','xor_bcast','af_bcast','xor_ins','mul_ter','af_ter','byte_bcast','af_load','af_store','load_store']:
    add(pair,pair.split('_')*96)
# Independent shuffled replays. These are resource experiments, not functional loops.
for key,counts in [('prefix',dict(af=392,xor=904)),('fold',dict(ab=392,xor=520,ter=192)),
                   ('column',dict(mul=704,xor=704,ter=256,byte=576,bcast=576)),
                   ('inner',dict(af=46,mul=8,xor=126,shuf=20,byte=8,bcast=8,ins=48)),
                   ('inner3',dict(af=46,mul=8,xor=98,ter=14,shuf=20,byte=8,bcast=8,ins=48))]:
    for seed in range(3):
        mix=[k for k,num in counts.items() for _ in range(num)]
        random.Random(seed).shuffle(mix)
        add(key+str(seed),mix)
Path('micro.S').write_text('\n'.join(asm+['.section .note.GNU-stack,"",@progbits'])+'\n')
Path('micro.h').write_text('\n'.join(hdr+['void run(){']+calls+['}'])+'\n')
