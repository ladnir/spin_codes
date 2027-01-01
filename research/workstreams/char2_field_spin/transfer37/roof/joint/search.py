"""Interleave independent four-load waves and reserve ZMMs for repeated matrices."""
import re
pinregs=[30,29,28,27,26,21]
V=re.compile(r'\b[xyz]mm(\d+)')
def regs(s):return {int(i) for i in V.findall(s)}
def unpack(l):
    op,_,args=l.partition(' ')
    dst,_,src=args.partition(',')
    wr=regs(dst)
    rd=regs(src)
    if op.startswith('vptern') or '{k' in dst:rd|=wr
    return rd,wr
def alloc(body,count,carry):
    # z0:3 = state, z31 = refresh selector, first lane of 22:25 may
    # cross the back edge. Allocate the other names by exact live ranges.
    outs={0,1,2,3,31}
    if carry:outs.update(range(22,26))
    after=[]
    for l in reversed(body):
        after.append(outs)
        rd,wr=unpack(l)
        outs=(outs-wr)|rd
    names={i:i for i in outs}
    result=[]
    for l,live in zip(body,reversed(after)):
        op,_,args=l.partition(' ')
        dst,sep,src=args.partition(',')
        rd,wr=unpack(l)
        def rep(m):return m[0][:3]+str(names[int(m[1])])
        right=V.sub(rep,src)
        if wr:
            z,=wr
            if z not in rd:
                names.pop(z,None)
                used={v for k,v in names.items() if k in live}
                avail=set(range(4,31))-set(pinregs[:count])-used
                if z<4 or z==31 or (carry and z in range(22,26) and dst.startswith('xmm')):
                    assert z not in used
                    new=z
                else:
                    # Reuse a dead source first when the original destination
                    # has become a matrix register.
                    assert avail,(z,l,names,count)
                    new=z if z in avail else min(avail)
                assert new not in pinregs[:count]
                names[z]=new
            left=V.sub(rep,dst)
        else:left=dst
        result.append(op+' '+left+sep+right)
        names={k:v for k,v in names.items() if k in live}
    assert all(k==v for k,v in names.items())
    return result

def l1(t,family,n,lead):
    # Issue indexed hints for the NEXT epoch, only on the steady path.
    # Its route entries are valid even in the last steady iteration.
    a=t.index('.LscanBatch:\n')+len('.LscanBatch:\n')
    b=t.index('add r13,1024',a)
    body=t[a:b].splitlines()
    point=len(body)-lead
    if family in ('reuse','hold'):
        point-=4
        if family=='hold':point-=4
        origin=next(i for i,l in enumerate(body) if l=='movzx eax,WORD PTR [rdx+128]')
        assert origin==point and body[point+4].startswith('v')
        body[point:point+4]=[]
    if family=='hold':
        assert sum('[rdi+' in l for l in body[point:])==4
        assert not any('movzx' in l for l in body[point:])
    else:assert not any('movzx' in l or '[rdi+' in l for l in body[point:])
    targets=list(range(n))
    if family=='tail':targets=list(range(64-n,64))
    if family=='lane':targets=[(k%16)*4+k//16 for k in range(n)]
    if family in ('reuse','hold'):
        targets=[4*(j%4)+j//4 for j in range(n-1,-1,-1)]
        targets[-4:]=[0,4,8,12]
    gprs=['eax','ebx','r14d','r15d']
    addr=['rax','rbx','r14','r15']
    chunks=[]
    for j in range(0,n,4):
        chunks.append([f'movzx {g},WORD PTR [rdx+{128+2*k}]' for g,k in zip(gprs,targets[j:j+4])]
                     +[f'prefetcht0 [rdi+{r}*8]' for r in addr])
    for j in reversed(range(len(chunks))):
        i=point+(lead*j//len(chunks) if family=='spread' else 0)
        body[i:i]=chunks[j]
    return t[:a]+'\n'.join(body)+'\n'+t[b:]

def adjust(t,order='base',pins=(),carry=True,extra=None,meta=''):
    for label in ('.LscanBatch:','.Llast:'):
        a=t.index(label)+len(label)+1
        b=t.index('add r13,1024',a)
        body=t[a:b].splitlines()
        if order!='base':
            start=next(i for i,x in enumerate(body) if x.startswith('movzx'))
            end=next(i for i,x in enumerate(body) if x.startswith('vpxord'))
            data=body[start:end]
            assert len(data)%8==0 and all(l.startswith(('movzx','vinsert','vmovdqa32')) for l in data)
            packets=[data[i:i+8] for i in range(0,len(data),8)]
            def packet(p):
                addr=int(p[0].split('+')[1].split(']')[0])
                return (addr//32,addr%8//2)
            if order=='lane':packets.sort(key=lambda p:packet(p)[::-1])
            if order=='dual':packets.sort(key=lambda p:(packet(p)[1]//2,packet(p)[0]))
            if order=='late':packets.sort(key=lambda p:(packet(p)[1]==3,packet(p)[0]))
            if order=='early':packets.sort(key=lambda p:(packet(p)[1]!=0,packet(p)[0]))
            if order=='half':packets.sort(key=lambda p:(packet(p)[0]//2,packet(p)[1]))
            body[start:end]=sum(packets,[])
        if pins:body=alloc(body,len(pins),carry and label=='.LscanBatch:')
        t=t[:a]+'\n'.join(body)+'\n'+t[b:]
    for i,k in enumerate(pins):
        z='zmm'+str(pinregs[i])
        ref=(f'QWORD PTR [r9+{64*k}]{{1to8}}' if k<9 else f'ZMMWORD PTR [r9+{hex(64*k)}]')
        assert ref in t
        t=t.replace(ref,z)
        t=t.replace('.LscanRegion:',f'    vmovdqa64 {z},[r9+{64*k}]\n.LscanRegion:')
    if extra:t=l1(t,*extra)
    if meta:
        # Steady iterations always have a successor. Each hint below
        # lands in its actual coefficient or route storage.
        marker='.LscanBatch:\n'
        burst=''
        if 'r' in meta:burst+='prefetcht0 [rdx+128]\nprefetcht0 [rdx+192]\n'
        if 'c' in meta:burst+='prefetcht0 [rcx+32]\n'
        if '1' in meta:burst=burst.replace('prefetcht0','prefetcht1')
        t=t.replace(marker,marker+burst)
    return t

def configs(s):
    if s in ('final','cache'):
        return [
            (1,'head',10,2,96),
            (1,'back',15,1,96),
            (1,'back',15,1,96,'base',(),False,('reuse',8,96)),
            (1,'back',15,1,96,'base',(),False,('reuse',8,96),'r1'),
            (1,'head',15,2,96,'base',(),True,('hold',8,96)),
            (1,'head',10,2,96,'base',(),True,('hold',8,96)),
            (1,'head',10,2,96),
            (1,'back',15,1,96,'base',(),False,('reuse',8,96),'r1')]
    if s=='carry':
        return [(1,'head',10,2,96),(1,'back',15,1,96,'base',(),False,('reuse',8,96))]+[
            (1,h,last,2,span,'base',(),True,('hold',n,span))
            for h,last in [('back',15),('head',10),('back',0),('head',15)]
            for n,span in [(4,96),(8,40),(8,64),(8,80),(8,96),(8,110),(12,96),(16,96)]
        ]+[(1,'back',15,1,96,'base',(),False,('reuse',8,96),'r1'),(1,'head',10,2,96)]
    if s=='combo':
        return [(1,'head',10,2,96),(1,'back',15,1,96)]+[
            (1,h,15,1,96,order,pins,False,('reuse',8,96),meta)
            for h in ('back','head')
            for order,pins,meta in [
                ('base',(),''),('base',(2,),''),('base',(2,7,8),''),
                ('base',(14,15,19),''),('base',(2,7,8,14,15),''),
                ('base',(),'r'),('base',(),'c'),('base',(),'rc'),
                ('base',(),'r1'),('base',(),'rc1')]]+[
            (1,h,last,0,96,order,(),False,('base',8,80))
            for h in ('head','back') for last in (15,0)
            for order in ('dual','lane','half')]+[(1,'head',10,2,96)]
    if s=='timing':
        return [(1,'head',10,2,96),(1,'back',15,0,96),(1,'back',15,1,64)]+[
            (1,h,last,int(fam=='reuse'),span if fam=='reuse' else 96,'base',(),False,(fam,n,span))
            for h,last in [('back',15),('head',10),('back',0)]
            for fam,n,span in [('base',8,k) for k in (24,40,56,64,80,128)]+
                [('base',12,64),('reuse',4,64),('reuse',8,64),('reuse',8,96),('reuse',12,96)]]
    if s=='indexed':
        return [(1,'head',10,2,96),(1,'head',10,0,96),(1,'back',15,0,96)]+[
            (1,h,last,0,96,'base',(),False,(family,n,span))
            for h,last in [('head',10),('back',15),('head',0)]
            for family,n,span in [('base',4,48),('base',8,64),('base',16,96),
                              ('lane',16,96),('tail',16,96),('base',32,128),
                              ('spread',16,96),('spread',32,160),('spread',64,160),
                              ('base',64,160),('base',16,24)]]
    if s=='lanes':
        return [(1,h,last,2,96,order) for h in ('head','back','odd')
                for last in (10,0) for order in ('base','early','lane','dual','late','half')]
    if s=='pins':
        return [(1,h,last,2,96,'base',pins) for h in ('head','back','odd') for last in (10,15)
                for pins in ((),(2,),(2,7,8),(14,15,19),(2,7,8,14,15),(2,7,8,14,15,19))]
    raise ValueError(s)
