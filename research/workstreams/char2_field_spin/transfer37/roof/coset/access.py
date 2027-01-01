"""Vary only the group traversal or the prefetches in the two outer sweeps."""
from pathlib import Path
import sys
variant=sys.argv[1]
text=Path("bench.cpp").read_text()
old="""    for(size_t g=0;g<p.rows;g+=4)
        group<side,cached>(input+128*g,tmp+g,stride,p.preparedBefore.data()+g*hd::beforeRegions<4>);"""
assert text.count(old)==1
if variant.startswith('rev'):
    tile=int(variant[3:])
    assert tile in (4,16,64)
    body=f"""    for(size_t block=0;block<p.rows;block+={tile}){{
        const auto first=side?p.rows-block-{tile}:block;
        for(size_t g=first;g<first+{tile};g+=4)
            group<side,cached>(input+128*g,tmp+g,stride,p.preparedBefore.data()+g*hd::beforeRegions<4>);
    }}"""
elif variant.startswith('pf'):
    _,distance,step,target=variant.split('_')
    d=4*int(distance)
    hint={'1':'_MM_HINT_T1','0':'_MM_HINT_T0','n':'_MM_HINT_NTA'}[target]
    body=f"""    for(size_t g=0;g<p.rows;g+=4){{
        if(g+{d}<p.rows){{
            const auto* next=reinterpret_cast<const char*>(input+128*(g+{d}));
            #pragma GCC unroll 16
            for(size_t h=0;h<128;h+={int(step)})_mm_prefetch(next+h*64,{hint});
        }}
        group<side,cached>(input+128*g,tmp+g,stride,p.preparedBefore.data()+g*hd::beforeRegions<4>);
    }}"""
else:
    assert variant=='orig'
    body=old
Path('access.cpp').write_text(text.replace(old,body))
