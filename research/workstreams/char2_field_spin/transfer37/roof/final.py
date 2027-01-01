"""Emit the selected hand schedule, cached-scratch variant and memory replays.
The replay uses the same address streams but the outputs have no meaning.
"""
import re
from pathlib import Path
from train import train
p,s=train(0,0,0,1)
m=Path('mix.S').read_text()
def out(name,data):
    Path(name).write_text(data)
out('linear.S',p)
out('burst.S',s)
out('cache.S',m.replace('mixAsm','mixCache').replace('vmovntdq','vmovdqa64'))
# Strip register-only ALU, preserve folded loads, scalar pointer ops, inserts,
# index chains, stores, constant traffic, scratch transfers and fences.
def strip(txt):
    lines=[]
    for l in txt.splitlines():
        a=l.strip()
        if a.startswith(('vptern','vpxor','vgf2','vshuf','vpshuf')):
            if '[' not in a:continue
            if a.startswith('vgf2'):
                l='    vpbroadcastq zmm31, '+a.split('QWORD')[1].split('{')[0].replace('PTR ','QWORD PTR ')
            elif a.startswith('vpxord'):
                l='    vmovdqa64 '+a.split()[1]+' '+a[a.index('['):]
            else:raise RuntimeError(l)
        if a.startswith('vmovntdq'):l=l.split(',')[0]+', zmm31'
        lines.append(l)
    return '\n'.join(lines)+'\n'
out('pretend.S',strip(p).replace('parity','memParity'))
out('pretendmix.S',strip(m).replace('mixAsm','memMix'))
out('pretendcached.S',strip(m).replace('mixAsm','memCache').replace('vmovntdq','vmovdqa64'))
out('pretendscan.S',strip(s).replace('scanAsm','memScan'))
b=Path('bench.cpp').read_text()
b=b.replace('template<int off,bool hand>', '''extern "C" void memParity0(const void*,void*,const u64*);
extern "C" void memParity32(const void*,void*,const u64*);
extern "C" void mixCache(const void*,void*,size_t,const uint8_t*,unsigned);
extern "C" void memMix(const void*,void*,size_t,const uint8_t*,unsigned);
extern "C" void memCache(const void*,void*,size_t,const uint8_t*,unsigned);
extern "C" void memScan(const void*,void*,const uint16_t*,const void*,size_t,const void*);
template<int off,bool hand>''')
b=b.replace('    prefix<off,(variant&1)!=0>(src,x);','''    if constexpr(variant>=11){
        if constexpr(off)memParity32(src,x,mats);else memParity0(src,x,mats);
    }else prefix<off,(variant&1)!=0>(src,x);''')
b=b.replace('    if constexpr(variant&2)mixAsm', '''    if constexpr(variant==10)mixCache(x,tmp+off*4*stride,16*stride,keys+off*36,off);
    else if constexpr(variant==11)memMix(x,tmp+off*4*stride,16*stride,keys+off*36,off);
    else if constexpr(variant==12)memCache(x,tmp+off*4*stride,16*stride,keys+off*36,off);
    else if constexpr(variant&2)mixAsm''')
b=b.replace('    for(size_t i=0;i<p.rows;i+=32){','''    constexpr size_t tile=(variant==10||variant==12)?4:32;
    for(size_t i=0;i<p.rows;i+=tile){''').replace('g<i+32;','g<i+tile;')
b=b.replace('    _mm_sfence();','    if constexpr(variant!=10&&variant!=12)_mm_sfence();')
b=b.replace('    else if constexpr(id>=5)scanAsm','''    else if constexpr(id>=11)memScan(tmp,out,p.stripedRoute.data(),p.stripedRefresh.data(),p.rows,table);
    else if constexpr(id>=5)scanAsm''')
b=b.replace('constexpr int om=id%5;', '''constexpr int om=id>=10?id:id%5;
    if constexpr(id>=11)require(reps>0 && group!=2,"replay must be isolated");''')
b=b.replace('        printf("digest,','        if constexpr(id<11)printf("digest,')
b=b.replace("case '0'+n:","case (n<10?'0'+n:'a'+n-10):").replace('GO(9);','GO(9);GO(10);GO(11);GO(12);')
out('final.cpp',b)
