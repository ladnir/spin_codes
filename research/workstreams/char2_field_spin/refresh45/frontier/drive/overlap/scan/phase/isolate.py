import sys,re
from pathlib import Path
mode=sys.argv[1]
s=Path('diag.S').read_text()
if mode in ('d','r'):
    inst,base=('rdx','512') if mode=='d' else ('rcx','256')
    # Force disp32 length on the add-immediate with a zero increment.
    s=s.replace(f' add {inst},{base}\n',f' .byte 0x48,0x81,0x'+('c2' if mode=='d' else 'c1')+',0,0,0,0\n')
if mode in ('k6','r6','both'):
    def shift(m):
        r=m[1]
        early=(mode=='both' or mode==('r6' if r=='rcx' else 'k6'))
        return f'prefetcht0 [{r}+{int(m[2])+(768 if r=="rcx" else 2048)*early}]'
    s=re.sub(r'prefetcht0 \[(rcx|rdx)\+(\d+)\]',shift,s)
if mode=='l1':s=s.replace('prefetcht1','prefetcht0')
print(s)
