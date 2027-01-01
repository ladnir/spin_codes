"""SysV fixed K20 handoff experiments. Emit counted straight-line microkernels."""
import re,sys
from pathlib import Path
prefix=Path('../final/gen_p3.S').read_text()
mix=Path('../final/outer_mix_nt_1_128.S').read_text()
asm=[mix[mix.index('.intel_syntax'):mix.index('.globl')]]
triplist=[]
def kernel(idx,style='serial',const='keep',lead=2,where=0,low=False,bypass=-1,zipper=0,spread=0,tune=0,delay=16):
    name='produceTile'+str(idx)
    out=[]
    def emit(*ss):out.extend(ss)
    trips=[]
    def loop(tag,n):
        if tag!='prime':trips.append(n)
        emit(f'mov ebp,{n}', '.p2align 5',f'.L{name}{tag}:')
    def end(tag):emit('dec ebp',f'jne .L{name}{tag}')
    def mat(side):
        s=prefix.split(f'p3_{side}:')[1].split('1:\n')[0]
        return [l.replace('rdx','r12') for l in s.splitlines() if l.startswith('vpbroadcastq')]
    def masks():
        for j in range(4):emit(f'vmovdqa64 zmm{28+j},[rip+.LmixMasks+{64*j}]')
    def perm(side):
        # [prefix iteration, mixer double-pair, pair within double-pair]
        # Transpose the two coordinates every coset for exact slot recycling.
        return (16,2) if (side==0) != bool(tune&1) else (2,16)
    def pinit(side,base=0):
        emit('mov r14,rdi','mov r15d,64',f'lea rbx,[r13+{base}]')
    def pbody(side,mode='keep',send=False):
        start=len(out)
        text=prefix.split(f'p3_{side}:')[1].split('1:\n')[1].split('add rdi,rcx')[0]
        sub={}
        for j,l in enumerate(mat(side)):
            if mode=='resident' and j<4:
                sub[24+j]='zmm'+str(j+24)
                continue
            if mode=='reload' or (mode=='hybrid' and j<2):
                emit(l.replace('zmm'+str(24+j),'zmm'+str(18+j)))
                sub[24+j]='zmm'+str(18+j)
            elif mode!='keep':
                sub[24+j]='QWORD PTR '+l.split(',')[1]+'{1to8}'
        for s in text.splitlines():
            s=s.replace('rdi','r14').replace('rdx','r12')
            if '[rsi+' in s:
                v=int(s.split(',zmm')[1])
                if send and v<bypass:continue
                off=(perm(side)[1]*(v//2)+v%2)*64 if style=='reuse' else 128*v
                s=f'vmovdqa64 [rbx+{off}],zmm{v}'
            if sub:s=re.sub(r'zmm(2[4-9]|30)\b',lambda m:sub[int(m[1])],s)
            emit(s)
        if send:
            # z26 and z27 survive until the opposite mixer reads its first two pairs.
            for j in range(start,len(out)):
                out[j]=re.sub(r'\bzmm([01])\b',lambda m:'zmm'+str(26+int(m[1])) if int(m[1])<bypass else m[0],out[j])
        if style=='reuse':emit(f'add rbx,{perm(side)[0]*64}')
        else:emit('add rbx,r15')
        emit('add r14,r15','xor r15d,1920')
    def hint():
        n=4 if spread else 8
        for j in range(n):emit(f'prefetcht{int(abs(spread)!=2)} [r9+{64*j}]')
        emit(f'add r9,{64*n}')
    def lower(body):
        # 18 data names. Stream two packed keys, one expanded pair. 
        # Independent successive definitions are renamed by the core.
        tail=body.index('lea r10, [rsi+rdx*4]')
        start=next(i for i,s in enumerate(body) if s.startswith('vpbroadcastb'))
        early=body[:start]
        x=body[start:tail]
        expand=[s for s in x if s.startswith('expand2')]
        prod=[s for s in x if s.startswith('mul2')]
        keys=[s for s in x if s.startswith(('vbroadcast','vpbroadcastd'))]
        assert len(expand)==len(prod)==9 and len(keys)==6
        core=[s.replace('zmm27','zmm22') for s in x if s not in expand+prod+keys]
        def broadcast(n):
            return [re.sub(r'zmm\d+',f'zmm{18+j}',keys[2*n+j]) for j in range(2)]
        def shuf(i):
            return f'expand2 zmm20,zmm21,zmm18,zmm19,zmm{28+i%4}'
        # Only strip expanded-key operands, keeping data registers 2 and 11.
        def product(i):
            return ','.join(prod[i].split(',')[:2])+',zmm20,zmm21'
        t=early+core[:5]+broadcast(0)+core[5:9]+[shuf(0)]
        assert core[9].startswith('vpxord zmm0') and len(core)==31,core
        t+=core[9:23]+[product(0),shuf(1)]
        t+=core[23:27]+[product(1),shuf(2),product(2),shuf(3)]
        t+=broadcast(1)+[product(3),shuf(4),product(4),shuf(5)]
        t+=core[27:29]+[product(5),shuf(6),product(6),shuf(7)]
        t+=broadcast(2)+core[29:]+[product(7),shuf(8),product(8)]
        assert len(t)==tail
        return t+body[tail:]
    def mbody(side,k=0,receive=False):
        start=len(out)
        if (side==0 or spread) and where==0:hint()
        text=mix.split('.LmixPair:\n')[1].split('    cmp rcx')[0]
        for s in re.sub(r'/\*.*?\*/','',text,flags=re.S).splitlines():
            s=s.strip()
            if not s or 'add rdi' in s:continue
            def addr(m):
                off=int(m[1] or 0)
                if style=='reuse':
                    row,col=divmod(off//64,32)
                    off=((2*row+col)*perm(side)[0]+k)*64
                else:off+=k*128
                return f'[r11+{off}]'
            s=re.sub(r'\[rdi(?:\+(\d+))?\]',addr,s)
            emit(s)
        if low:out[start:]=lower(out[start:])
        if receive and k<bypass:
            reg='zmm'+str(26+k)
            v=[]
            for s in out[start:]:
                if s.startswith('vmovdqu64 zmm12'):continue
                if s.startswith('vgf2p8mulb zmm3,') or s.startswith('vpxord zmm12,'):
                    s=s.replace(', zmm12,',', '+reg+',')
                v.append(s)
            out[start:]=v
        if (side==0 or spread) and where==1:hint()
    def block(side,prime=False):
        pinit(side)
        emit(*mat(side))
        tag='prime' if prime else 'p'+str(side)
        loop(tag,7 if prime and bypass>=0 else 8)
        pbody(side)
        end(tag)
        if prime and bypass>=0:pbody(side,'fold',True)
    def serial(side):
        block(side)
        masks()
        emit('mov r11,r13',f'mov r8d,{side}')
        tag='m'+str(side)
        loop(tag,16)
        mbody(side)
        emit('add r11,128')
        end(tag)
    def weave(start,mid):
        # Delay NT stores into the following independent prefix. Reserve
        # mixer outputs 0:3,9:12, map the eight overlapping prefix names to 18:25.
        assert style=='reuse' and bypass<0
        m,p=out[start:mid],out[mid:]
        remap={v:18+i for i,v in enumerate([0,1,2,3,9,10,11,12])}
        def rename(l):
            return re.sub(r'\bzmm(\d+)\b',lambda x:'zmm'+str(remap.get(int(x[1]),int(x[1]))),l)
        p=list(map(rename,p))
        if const!='fold':
            # Broadcast the two common coefficients into free names after the loads.
            assert const=='hybrid'
            br,p=p[:2],p[2:]
            br=[l.replace('zmm18','zmm26').replace('zmm19','zmm27') for l in br]
            p=p[:16]+br+[l.replace(',zmm18,0',',zmm26,0').replace(',zmm19,0',',zmm27,0')
                         if l.startswith('vgf2p8affine') else l for l in p[16:]]
        if tune&2:p[:16]=reversed(p[:16])
        s=next(i for i,l in enumerate(m) if l.startswith('vmovntdq'))
        assert m[s+8].startswith('lea rsi') and p[15].startswith('vmovdqa64')
        # Prefix names 18..25 are free after the last multiply.
        look=[x for x in p[:16] if int(x.split('zmm')[1].split(',')[0])>=18]
        assert len(look)==8
        if zipper<0:
            dst=next(i for i,l in enumerate(m) if l.startswith('lea r10'))
            m=m[:dst]+look+m[dst:]
            p=[x for x in p if x not in look]
            s+=8
        # Early, mid-transform, or immediately before local stores.
        a=abs(zipper)
        first=next(i for i,l in enumerate(p) if l.startswith('vmovdqa64 [rbx'))
        at=[0,8,delay,first//2,first,first,first][a]
        left=[0,0,0,0,0,4,0][a]
        if a==6:
            q=p[:first]
            for j,v in enumerate(m[s:s+8]):q.insert((j+1)*first//9+j,v)
            out[start:]=m[:s]+q+m[s+8:]+p[first:]
        else:out[start:]=m[:s+left]+p[:at]+m[s+left:]+p[at:]
    def overlap(side):
        other=32-side
        pinit(other,8192 if style!='reuse' and side==0 else 0)
        emit(f'lea r11,[r13+{8192 if style!="reuse" and side else 0}]',f'mov r8d,{side}')
        tag='z'+str(side)
        if const=='resident':
            for j,l in enumerate(mat(other)[:4]):
                emit(l)
        def iteration(first=False,last=False):
            before=len(out)
            if style=='pmm':pbody(other,const)
            mbody(side,0,first)
            if style=='mpm':pbody(other,const)
            start=len(out)
            mbody(side,1,first)
            mid=len(out)
            if style in ('reuse','mmp'):pbody(other,const,last)
            if zipper:weave(start,mid)
            if tune&4:
                # Launch second mixer loads before first NT stores.
                head=next(j for j in range(before,start) if out[j].startswith('vmovntdq'))
                cut=next(j for j in range(start,len(out)) if out[j].startswith('vpbroadcastb'))
                take=out[cut:cut+5]
                assert take[-1].startswith('vmovdqu64 zmm12')
                for j in range(4):
                    r='zmm'+str(9+j)
                    use='zmm'+str(4+j)
                    take[1+j]=take[1+j].replace(r+',',use+',')
                    for h in range(cut+5,cut+30):
                        s=out[h]
                        if s.startswith('vgf2p8mulb') or s.startswith('vpxord '+r+','):
                            out[h]=re.sub(r',\s*'+r+',',', '+use+',',s)
                del out[cut:cut+5]
                out[head:head]=take
            emit(f'add r11,{perm(side)[1]*64 if style=="reuse" else 256}')
        if bypass>=0:iteration(True)
        loop(tag,6 if bypass>=0 else 8)
        iteration()
        end(tag)
        if bypass>=0:iteration(False,True)
    overlap_on=style in ('reuse','mmp','pmm','mpm')
    # rdi input, rsi scratch, rcx key cursor, r12 matrices, r13 tile, r9 hints.
    emit('.p2align 6',f'.globl {name}',f'.type {name},@function',name+':',
         'push rbp','push rbx','push r12','push r13','push r14','push r15',
         'mov r13,r8','mov r12,rcx','mov rcx,rdx','mov edx,133504','mov eax,400512',
         'lea r10,[rdi+16777216]','push r10','push rdi')
    if overlap_on:
        block(0,True)
        masks()
    # end and start use two otherwise idle mask registers, no stack traffic in loop.
    emit('pop r10','kmovq k1,r10','pop r10','kmovq k2,r10',
         '.p2align 6',f'.L{name}tile:',
         f'lea r9,[rdi+{8192*lead}]','lea r10,[r9-16777216]',
         'kmovq r11,k2','cmp r9,r11','cmovae r9,r10')
    if overlap_on:
        overlap(0)
        emit('add rdi,8192','kmovq r10,k1','kmovq r11,k2','cmp rdi,r11','cmove rdi,r10')
        overlap(32)
    else:
        serial(0)
        serial(32)
        emit('add rdi,8192')
    emit(f'sub rsi,{133504*256-64}',f'kmovq r10,{"k1" if overlap_on else "k2"}','cmp rdi,r10',f'jne .L{name}tile',
         'pop r15','pop r14','pop r13','pop r12','pop rbx','pop rbp','ret',f'.size {name},.-{name}')
    asm.append('\n'.join(out))
    triplist.append(' '.join(map(str,trips)))
    return 16384 if overlap_on and style!='reuse' else 8192

plans=[('serial',)]+[(s,c) for c in ('reload','hybrid','fold') for s in ('mmp','mpm','pmm','reuse')]
if sys.argv[1]=='pressure':
    plans=[('serial',)]+[('reuse',c,lead,where,low) for low in (False,True)
        for c in ('reload','hybrid','fold','resident') if low or c!='resident'
        for lead,where in [(2,0),(2,1),(1,0),(3,0)]]
    plans+=[('reuse',c,2,0,True,b) for c in ('reload','fold') for b in (0,1,2)]
if sys.argv[1]=='weave':
    plans=[('reuse','fold',2,0,False,-1,z,s) for s in (0,1) for z in (0,1,2,3,4,5,6,-1,-2,-3,-4,-5,-6)]
    plans+=[('reuse','fold',l,0,False,-1,0,s) for s in (1,2) for l in (1,2,3,4)]
if sys.argv[1]=='tune':
    plans=[('reuse',c,2,0,False,-1,2,0,j,n) for c in ('fold','hybrid')
            for j in range(8) for n in (12,16)]
    plans+=[('reuse','fold',2,0,False,-1,2,0,0,n) for n in (18,20,24)]
if sys.argv[1]=='test':
    plans=[('reuse','fold'),('reuse','fold',2,0,False,-1,2),
           ('reuse','fold',2,0,False,-1,2,0,4),('reuse','hybrid',2,0,False,-1,2,0,4),
           ('reuse','hybrid',2,0,False,-1,2,0,5)]
decl=['template<int> struct PlanAsm;']
for i,plan in enumerate(plans,1):
    b=kernel(i,*plan)
    decl.append(f'extern "C" Produce produceTile{i}; template<> struct PlanAsm<{i}>{{ static constexpr auto fn=&produceTile{i}; static constexpr int bytes={b}; }};')
def save(file,seq):Path(file).write_text('\n'.join(seq)+'\n')
save('pipe.S',asm+['.section .note.GNU-stack,"",@progbits'])
save('trips.txt',triplist)
save('decl.h',decl)
save('layout.txt',['0 control']+[str(i)+' '+' '.join(map(str,p)) for i,p in enumerate(plans,1)])
save('cases.inc',[f'GO({i});' for i in range(len(plans)+1)])
s=Path('../confirm/bench.cpp').read_text().replace('Kernel<id>','Kernel<1>').replace('struct Profile{','#include "wrap.h"\nstruct Profile{')
s=s.replace('    outerAsm<','    if constexpr(id)feed<id>(p,input,tmp);else outerAsm<')
Path('bench.cpp').write_text(s)
