"""Retain the measured linear prefix, grouped hints, mixer and inner body."""
from train import train
from pathlib import Path
p,s=train(0,0,0,1)
def once(src,before,after):
    assert src.count(before)==1, before
    return src.replace(before,after)
def half(text,func,compact):
    # SysV argument seven follows the return PC and five saved GPRs.
    a=text.index('    vpxord zmm0, zmm0, zmm0')
    b=text.index('.LscanRegion:',a)
    text=text[:a]+'    mov rax,[rsp+48]\n'+''.join(
        f'    vmovdqa64 zmm{i},[rax+{64*i}]\n' for i in range(4))+text[b:]
    text=once(text,'    sfence','    mov rax,[rsp+48]\n'+''.join(
        f'    vmovdqa64 [rax+{64*i}],zmm{i}\n' for i in range(4))+'    sfence')
    text=once(text,'shl r11, 8','shl r11, 7')
    if compact:text=once(text,'lea r12, [r8*8+64]','lea r12, [r8*8]')
    return text.replace('scanAsm',func)
Path('linear.S').write_text(p)
Path('burst.S').write_text(s)
Path('half.S').write_text(half(s,'scan128',False))
Path('compact.S').write_text(half(s,'scanTight',True))
Path('cache.S').write_text(Path('mix.S').read_text().replace('mixAsm','mixCache').replace('vmovntdq','vmovdqa64'))
