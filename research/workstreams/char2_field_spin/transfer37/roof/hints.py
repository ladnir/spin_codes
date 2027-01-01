"""Separate the placement of hints from the arithmetic. Run in a new scratch dir."""
import sys,re
from pathlib import Path
scan=Path("scan.S").read_text()
prefix=Path("prefix.S").read_text()
def burst(base,n,offset=0,level=1,step=1):
    return ''.join(f'    prefetcht{level} [{base}+{offset+64*i}]\n' for i in range(0,n,step))
def tweak(inside, distance,level,step):
    s=scan
    if inside>=0:
        s=re.sub(r'    prefetcht1 .*\n','',s)
        s=s.replace('.LscanBatch:\n','.LscanBatch:\n'+burst('r13',inside))
    p=prefix
    if distance:
        # x86 speculative hints only. The largest lookahead is bounded by 16 KiB.
        p=p.replace(r'.Lwave\off:'+'\n',r'.Lwave\off:'+'\n'+burst('rdi',16,distance,level,step))
    return p,s
if __name__=='__main__':
    p,s=tweak(*map(int,sys.argv[1:]))
    Path('varp.S').write_text(p)
    Path('vars.S').write_text(s)
