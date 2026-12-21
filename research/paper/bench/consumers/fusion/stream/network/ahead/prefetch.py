"""Retain the large-input kernel's prefetches when delivering cached tiles."""
from pathlib import Path
import subprocess
root=Path.cwd()
epoch=root.parent/'epoch'
def run(args,wd=root):
    print(shlex.join(args),flush=True)
    subprocess.run(args,cwd=wd,check=True)
import shlex
src=(epoch/'asm/SpinTransposeOuter.S').read_text()
assert src.count('vmovntdq ')==32 and 'prefetcht2' in src
symbol='spin_transpose_outer_tile'
asm=src.replace('spin_transpose_outer',symbol).replace('vmovntdq ','vmovdqu64 ')
Path('tile.S').write_text(asm)
run(['gcc','-c','tile.S','-o','tile.o'])
run(['objcopy','--redefine-sym','spin_transpose_outer_cached='+symbol,'outer.o','pfouter.o'])
link=shlex.split(Path('outerlink.log').read_text().splitlines()[0])
assert str(root/'outer.o') in link
link[link.index(str(root/'outer.o')):link.index(str(root/'outer.o'))+1]=[str(root/'pfouter.o'),str(root/'tile.o')]
link[link.index('-o')+1]=str(root/'pfbench')
run(link,epoch/'low/out/build/linux/frontend')
