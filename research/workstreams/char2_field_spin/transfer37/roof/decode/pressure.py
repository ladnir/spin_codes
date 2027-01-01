"""Supplementary cyclic window counts. Run inside a build after disassembly."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path.cwd()))
import census as c,re
fs=dict(c.parse(Path('asm.txt').read_text()).values())
print('id peak_loads128 peak_vector_writes128 peak_extractions128 cycles_per_epoch_at_goal')
for j in range(len(Path('map.inc').read_text().splitlines())):
    fn=fs['joint'+str(j)]
    a,b=c.loops(fn)[0]
    body=fn[a:b]
    def peak(pred):
        v=list(map(pred,body))*2
        return max(sum(v[i:i+128]) for i in range(len(body)))
    print(j,peak(lambda x:bool(c.census([x])['loads'])),
          peak(lambda x:bool(re.match(r'[xyz]mm',x.args))),
          peak(lambda x:x.op.startswith('vpextr')),round(5.8*32,1))
