"""Align each corresponding scan to the same 16 entry offsets."""
from pathlib import Path
import sys
header,_,code=Path('picked.S').read_text().partition('.text')
print(header)
if sys.argv[1]=='orig':
    code=Path('candidate.S').read_text().split('diag_scan:\n')[1].split('.size diag_scan')[0]
else:code=code.split('refresh_scan:\n')[1].split('.size refresh_scan')[0]
print('.text\n.balign 65536')
defs=[]
cases=[]
names=[f'pos{i}' for i in range(16)]
for i,n in enumerate(names):
    print('.global '+n+'\n'+n+':\n'+code)
    print(f'.size {n}, .-{n}\n.org {n}+{16384+576}')
    defs.append(f'extern "C" Hand {n};')
    cases.append(f'case {i}:return run<{n}>(c,counts,setup);')
print('.section .note.GNU-stack,"",@progbits')
defs.append('constexpr int nc=16;\nconst char* names[]={'+','.join('"'+x+'"' for x in names)+'};')
Path('cases.inc').write_text('\n'.join(cases)+'\n')
Path('variants.h').write_text('\n'.join(defs)+'\n')
