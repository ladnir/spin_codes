# Reproduce the executed vector order with 24 rotating, independent chains.
from pathlib import Path
import sys
import census as c
funcs=dict(c.parse(Path('last.txt').read_text()).values())
code=Path('micro.py').read_text()
exec(code[:code.index('for name in ops:')])
ops['widekey']='vbroadcasti32x4 zmm{d}, XMMWORD PTR [rsi+{i}]'
ops['small']='vpbroadcastb zmm{d}, eax'
def mix(name):
    body=funcs[name]
    a,z=c.loops(body)[0]
    keys=[]
    for i in body[a:z]:
        op=i.op
        if op.startswith('vgf2p8affine'):keys.append('ab' if '[' in i.args else 'af')
        elif op.startswith('vpxor'):keys.append('xor')
        elif op.startswith('vpternlog'):keys.append('ter')
        elif op.startswith('vshuf'):keys.append('shuf')
        elif op=='vpshufb':keys.append('byte')
        elif op=='vgf2p8mulb':keys.append('mul')
        elif op=='vinserti32x4':keys.append('ins')
        elif op=='vpbroadcastd':keys.append('bcast')
        elif op=='vbroadcasti32x4':keys.append('widekey')
        elif op=='vpbroadcastb':keys.append('small')
    return keys
for name,keys in [('outer',mix('parity0')*8+mix('mixAsm')*16+mix('parity32')*8+mix('mixAsm')*16),
                  ('inner',mix('scanAsm'))]:
    print(name,len(keys))
    add(name,keys)
exec(code[code.index("Path('micro.S').write_text"):])
