from pathlib import Path
import sys
new=sys.argv[1]=='rot'
s=Path('rotated.S' if new else 'spread.S').read_text()
header=s[:s.index('.text')]
symbol='rot_scan' if new else 'spread438'
body=s[s.index('.global '+symbol):].split('.section .note')[0]
print(header)
defs=['#include "rotated.h"']
cases=[]
names=[f'pos{i}' for i in range(16)]
# Align each link independently and require the same absolute offsets.
print('.text\n.balign 65536')
for i,name in enumerate(names):
    print(body.replace(symbol,name))
    print(f'.org {name}+8768')
    defs.append(f'extern "C" Hand {name};')
    defs.append(f'''struct L{i}:Reference {{
        static constexpr auto scan={name};''')
    if new:
        defs.append('''    static void pack(const uint16_t* route,uint16_t* dst){
        for(int i=0;i<2097152;i++){
            int p=route[i],b=p/4;
            dst[i]=64*b+8*((i/4096+3*(b/128))%8)+2*(p%4);
        }
    }
    template<bool side>
    static HOT void produce(const Rec* in,V* w,const U* key,Rec* dst,const Tw* t){
        rotated_producer<side>(in,w,key,dst,t);
    }''')
    defs.append('};')
    cases.append(f'case {i}:return run<L{i}>(c,counts,setup);')
print('.section .note.GNU-stack,"",@progbits')
defs.append('constexpr int nc=16;\nconst char* names[]={'+','.join('"'+x+'"' for x in names)+'};')
Path('cases.inc').write_text('\n'.join(cases)+'\n')
Path('variants.h').write_text('\n'.join(defs)+'\n')
