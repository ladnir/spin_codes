set -euo pipefail
export TMPDIR=$PWD
source guard.sh >attribute.host
sha256sum --quiet -c c1/build
# Two separate links preserve the same instruction addresses in each pair.
sed -e 's/#include "mixed.h"/#include "phase.h"/' -e 's/mixed_producer/phase_producer/g' trial.cpp >placement.cpp
for m in space route keys;do
   label=0_20_3_2_0
   if test "$m" = route;then label=0_20_3_2_0_6;fi
   if test "$m" = keys;then label=0_20_3_2_0_7;fi
   python3 -B spread.py release "$label" >body.S
   python3 -B - "$m" <<'PY'
import sys
from pathlib import Path
src=Path('body.S').read_text()
head,body=src.split('.text',1)
names=[f'pos{i}' for i in range(16)]
with open('place.S','w') as f:
    print(head,file=f)
    for i,s in enumerate(names):
        print('.text\n.balign 64',file=f)
        print(body.split('.section .note')[0].replace('spread438',s),file=f)
        print('.balign 64\n.org '+s+'+8768',file=f)
    print('.section .note.GNU-stack,"",@progbits',file=f)
with open('variants.h','w') as f:
    print('constexpr int nc=16;constexpr bool diagnostic[nc]={};',file=f)
    for s in names:print('extern "C" Hand '+s+';',file=f)
    print('const char* names[]={"'+'","'.join(names)+'"};',file=f)
Path('cases.inc').write_text(''.join(f'case {i}:return encode<{s},pmc>(c,acc);\n' for i,s in enumerate(names)))
PY
   timeout 90 g++-15 -O3 -march=znver4 -std=c++20 -DWIDTH=128 -DREGIONS=512 placement.cpp base.S drive.S final.S phase.S place.S -o "$m"
   objdump -d "$m"|grep -E '^[0-9a-f]+ <pos[0-9]+>:' >"$m.addr"
   cmp plain.addr "$m.addr"
   sha256sum place.S placement.cpp variants.h cases.inc "$m" >"$m.build"
done
for m in space keys route tuned plain route keys space; do
   timeout 50 "./$m" 16 10 113 >>"a$m.log"
done
python3 -B slow.py a*.log
