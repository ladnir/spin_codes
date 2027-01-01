"""Rebalance the *whole* load stream. Include address-only rotation."""
from epoch import bind,emit,emitloops,loop,route,rewrite

def interleave(core,ops,start,end):
    out=core.copy()
    for j in reversed(range(len(ops))):
        i=start+j*(end-start)//len(ops)
        out[i:i]=ops[j]
    return out

def scalar(name,n,span):
    first=loop[16:16+n]
    assert all(l.startswith('movzx') for l in first)
    new=[l.replace('[rdx','[rdx+128') for l in first]
    body=loop[:16]+loop[16+n:]
    assert all('movzx' not in l for l in body[-160:])
    steady=interleave(body,[[l] for l in new],len(body)-span,len(body))
    emitloops(name,first,steady,body)

def balanced(name,n,early,last,style):
    dest=[*range(22,30),*range(8,12),*range(18,22)]
    core=rewrite(dest)
    assert len(core)==231
    # Core positions for first reads in the four cosets are 0,29,61,101.
    # All first eight destinations are dead after instruction 50.
    assert core[16].startswith('vpxord zmm4,zmm22')
    assert core[16+29].endswith('zmm26')
    assert core[16+61].endswith('zmm8')
    assert core[16+101].endswith('zmm18')
    body=core.copy()
    for k in reversed(range(n//4,4)):
        d=dest[4*k:4*k+4]
        groups=route(d,k*32,style)
        begin,end=[(0,0),(0,25),(25,57),(57,97)][k]
        if early==1:begin=end=[0,0,10,23][k]
        if early==2:begin,end=[(0,0),(0,8),(8,26),(26,55)][k]
        if early==3:begin=end=[0,20,50,90][k]
        body=interleave(body,groups,16+begin,16+end)
    seed=[l for g in route(dest[:n],0,style) for l in g]
    if n:
        groups=route(dest[:n],128,style)
        assert last>=97
        steady=interleave(body,groups,len(body)-(215-last),len(body))
    else:steady=body
    emitloops(name,seed,steady,body)

def build():
    syms=['s17','s19']
    def add(f,*params):
        name='spipe'+str(len(syms))
        syms.append(name)
        print(name,f.__name__,*params)
        f(name,*params)
    add(emit,0,0,'chain')
    add(emit,1,64,'chain')
    add(emit,4,200,'chain')
    add(emit,8,200,'chain')
    add(emit,10,200,'chain')
    add(emit,8,0,'chain')
    for n in (1,2,4):
        for span in (0,68,160):add(scalar,n,span)
    for style in ('chain','wave'):
        for early in range(4):
            for n in (0,4):add(balanced,n,early,100,style)
    for n in (4,8):add(balanced,n,0,145,'chain')
    bind(syms+['s17'])
if __name__=='__main__':build()
