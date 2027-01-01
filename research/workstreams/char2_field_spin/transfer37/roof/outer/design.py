"""Emit explicit AVX512 outer kernels with compile-time bindings to the fixed scan."""
from pathlib import Path
import re,sys
from front import front
front('spipe16',(0,0,0,10),2,None,96)
scan=Path('gen_spipe16.S').read_text()
mix=Path('mix.S').read_text()
cfg=[]
def add(a='nt',b=None,tile=32,pad=1,w=1,pitch=128,rev=0,ahead=0):
    assert tile%(w*4)==0 and 64%tile==0 and pad>=1
    cfg.append((a,b or a,tile,pad,w,pitch,rev,ahead))

def burst(w,pitch):
    # Separate prefix tiles feed adjacent cache lines of the same eight regions.
    i=mix.index('    vpbroadcastb zmm27')
    j=mix.index('    lea rsi, [rsi+rdx*8]')
    block=mix[i:j].replace('    add rdi, 128\n','').replace('    add rcx, 72\n','').replace('    add r8d, 2\n','')
    hop=f'    add rdi,{pitch*64}\n    add rcx,2304\n    add rsi,64\n'
    reset=f'    sub rdi,{pitch*64*(w-1)-128}\n    sub rcx,{2304*(w-1)-72}\n    sub rsi,{64*(w-1)}\n    add r8d,2\n'
    return mix[:i]+hop.join([block]*w)+reset+mix[j:]

def kernel(mode,w,pitch):
    text=mix if w==1 else burst(w,pitch)
    if mode=='wb':text=text.replace('vmovntdq','vmovdqa64')
    elif mode!='nt':
        from schedule_outer import variant
        text=variant(text,mode)
    return text

def matrix():
    for tile in (32,4,8,16,64):add(tile=tile)
    for tile in (8,16,32,64):add(tile=tile,rev=1)
    for pad in (2,3,5,7,9,15,17,31,33,63,65):add(pad=pad)
    for a,b in [('wb','wb'),('wb','nt'),('nt','wb')]:
        for t in (4,32):add(a,b,t)
    for w in (2,4,8):
        for p in (128,129):add(w=w,pitch=p)
    for w in (2,4,8):add('wb',w=w,pitch=129)
    add()

def generate():
    lines=[]
    for i,(a,b,t,d,w,p,r,f) in enumerate(cfg):
        ss='scanPad'+str(d)
        assert '[r8*8+64]' in scan
        Path('outer_'+ss+'.S').write_text(scan.replace('spipe16',ss).replace('[r8*8+64]',f'[r8*8+{64*d}]'))
        def symbol(m):
            name=f'mix_{m}_{w}_{p}'
            Path('outer_'+name+'.S').write_text(kernel(m,w,p).replace('mixAsm',name))
            return name
        lines.append(f'KERNEL({i},p3_0,p3_32,{symbol(a)},{symbol(b)},{ss},{t},{d},{w},{p},{r},{f})')
        print(i,a,b,t,d,w,p,r,f)
    assert len(lines)<=36
    Path('map.inc').write_text('\n'.join(lines)+'\n')
    Path('cases.inc').write_text(''.join(f'GO({i});\n' for i in range(len(lines))))
    bench=Path('../pressure/bench.cpp').read_text()
    bench=bench[:bench.index('using Prefix=')]+'#include "outer.h"\n'+bench[bench.index('struct Profile'):]
    bench=bench.replace('K::mixer','K::left,K::right,K::tile,K::width,K::pitch,K::reverse,K::ahead')
    bench=bench.replace('const size_t extent','p.stride=p.rows+4*Kernel<id>::pad;\n    const size_t extent')
    bench=bench.replace('tmp(p.scratch())',f'tmp(256*(p.rows+{4*max(t[3] for t in cfg)}))')
    Path('bench.cpp').write_text(bench)
    verify=Path('../pressure/verify.py').read_text().replace('k//128+4','k//128+4*'+str([t[3] for t in cfg])+'[v]')
    Path('verify.py').write_text(verify)

if sys.argv[1]=='screen':matrix()
else:
    from schedule_outer import configure
    configure(add,sys.argv[1])
generate()
