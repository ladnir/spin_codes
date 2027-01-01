"""Compare two producer schedules with identical entry offsets for both sides."""
from pathlib import Path
import sys
batch=sys.argv[1]=='batch'
src=Path('output.S' if batch else 'rotated.S').read_text()
header,code=src.split('.text',1)
print(header)
code=code.split('.global rot_end')[0].split('.section .note')[0]
prefix='output_' if batch else 'rot_v0_'
first,second=code.split('.global '+prefix+'1\n')
second='.global '+prefix+'1\n'+second
print('.text\n.balign 65536')
defs=[]
cases=[]
names=[f'pos{i}' for i in range(16)]
for i,n in enumerate(names):
    p=n+'_'
    for j,body in enumerate([first,second]):
        print(body.replace(prefix,p))
        print(f'.org {p}{j}+{32768 if j==0 else 32768+576}')
    if batch:
        defs.append(f'extern "C" Batch {p}0,{p}1;')
        defs.append(f'using P{i}=Batches<{p}0,{p}1>;')
    else:
        defs.append(f'extern "C" Rotating {p}0,{p}0r,{p}1,{p}1r;')
        defs.append(f'using P{i}=Streams<{p}0,{p}0r,{p}1,{p}1r,rot_scan,524288,1,false,false>;')
    cases.append(f'case {i}:return run<P{i}>(c,counts,setup);')
print('.section .note.GNU-stack,"",@progbits')
defs.append('constexpr int nc=16;\nconst char* names[]={'+','.join('"'+x+'"' for x in names)+'};')
Path('cases.inc').write_text('\n'.join(cases)+'\n')
Path('variants.h').write_text('\n'.join(defs)+'\n')
