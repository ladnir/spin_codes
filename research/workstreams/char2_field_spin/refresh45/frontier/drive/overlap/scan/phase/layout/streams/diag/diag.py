"""Specialize the two diagonal layers of the verified 32-stream scan."""
from pathlib import Path
import sys,re
from collections import Counter
src=Path('rotated.S').read_text()
print(src.split('.text',1)[0])
print('.balign 64\ndsel:')
for i in range(4):
    for j in range(2):
        print('.byte',','.join(str(16*i+4*(k//16)+2*j+k%2) for k in range(64)))
print('.balign 64\nwordsel:')
for j in range(2):
    print('.word',','.join(str(2*(k//8)+j) for k in range(32)))
block=src[src.index('rot_scan:'):src.index('.size rot_scan')]
head,body=block.split('\n1:\n')
body,tail=body.split(' mov eax,ebx\n and eax,511')
tail=' mov eax,ebx\n and eax,511'+tail
r=body.splitlines()
# Merge on instruction boundaries. Leave control flow and region seams intact.
def mix(a,b,start,gap):
    end=len(a)
    for i in reversed(range(len(b))):
        k=min(start+i*gap,end)
        a[k:k]=b[i]
    return a
def v(i):return 'zmm'+str(i)
def ops(rows):
    return [x for x in rows if x.startswith(' ') and not x.startswith(' #')]
def diag(a,mode,t=16):
    # One state vector. A and B are expanded coefficients, H is swapped data.
    i=a%16
    p=f'[rdx+{16*a}]'
    A,B,H=map(v,[t,t+1,t+2])
    X=v(i)
    swap=f' vpshufb {H}, {X}, [rip+masks+128]'
    if mode in (1,2,3,4,5):
        load=[f' vbroadcasti32x4 {A}, XMMWORD PTR {p}']
        hi=f' vpshufb {B}, {A}, [rip+masks+64]'
        lo=f' vpshufb {A}, {A}, [rip+masks+0]'
        load+=[[hi,lo,swap],[swap,hi,lo],[hi,swap,lo],[hi,lo,swap],[hi,lo,swap]][mode-1]
    elif mode in (6,7,8,9):
        off=a%4*128
        if mode==7 and a<=28:off=0
        else:p=f'[rdx+{a//4*64}]'
        load=[f' vmovdqa64 {A}, [rip+dsel+{off}]',f' vmovdqa64 {B}, [rip+dsel+{off+64}]']
        if mode==8:
            load+=[f' vmovdqa64 {H}, {p}',f' vpermb {B}, {B}, {H}',f' vpermb {A}, {A}, {H}']
        else:load+=[f' vpermb {B}, {B}, {p}',f' vpermb {A}, {A}, {p}']
        load+=[swap]
    else:raise ValueError(mode)
    f=f' vgf2p8mulb {H}, {H}, {B}'
    g=f' vgf2p8mulb {X}, {X}, {A}'
    return load+([g,f] if mode==4 else [f,g])+[f' vpxord {X}, {X}, {H}']

def pair(a,mode):
    if mode==0:
        assert a<16
        seq=[' vmovdqa64 zmm18, [rip+masks+0]',' vmovdqa64 zmm19, [rip+masks+64]']
        for j in range(2):
            X=v(a+j)
            p=f'[rdx+{16*(a+j)}]'
            seq+=[f' vpermb zmm16, zmm19, {p}',f' vpshufb zmm17, {X}, [rip+masks+128]',
                  ' vgf2p8mulb zmm17, zmm17, zmm16',f' vpermb zmm16, zmm18, {p}',
                  f' vgf2p8mulb {X}, {X}, zmm16',f' vpxord {X}, {X}, zmm17']
        return seq
    if mode==5:
        # Four live temporaries. Interleave the second broadcast under the first multiply.
        x,y=diag(a,1),diag(a+1,1)
        return x[:1]+[y[0].replace('zmm16','zmm19')]+x[1:5]+[y[1].replace('zmm16','zmm19')]+x[5:]+[y[2].replace('zmm16, [','zmm19, [')]+y[3:]
    return diag(a,mode)+diag(a+1,mode)

def group(a):
    ix=[x for x in a if x.startswith(' movzx') or '[rdi+' in x and 'mm' in x]
    assert len(ix)%8==0
    rest=[x for x in a if x not in ix]
    return rest,[ix[k:k+8] for k in range(0,len(ix),8)]
def overlap(b,l,kind,pos,gap,advance):
    # Hold masks or 128-bit broadcasts in 18:19 while the local
    # transpose uses 16:17 and the dead first half of its input slot.
    x=20+4*((b+1)%3)
    z=l[:12]+[l[12+i].replace(v(18+i),v(x+i)) for i in range(2)]+l[14:16]
    dst=[x+2,16,x+3,17]
    for i in range(4):
        z.append(f' vshufi32x4 {v(dst[i])}, {v(16+i//2)}, {v(x+i//2)}, '+('0xdd' if i%2 else '0x88'))
    for i in range(4):
        z.append(l[20+i].replace(v(x+i),v(dst[i])))
    p=32*b
    if kind in (1,2,3):
        loads=[f' vmovdqa64 zmm{18+i}, [rip+masks+{64*i}]' for i in range(2)]
        keys=[f' vpermb {v(16+i)}, zmm19, [rdx+{p+i*16}]' for i in range(2)]
        keys+=[f' vpermb {v(x+i)}, zmm18, [rdx+{p+i*16}]' for i in range(2)]
        if kind==2:keys=[keys[i] for i in (0,2,1,3)]
    elif kind==4:
        loads=[f' vbroadcasti32x4 zmm{18+i}, XMMWORD PTR [rdx+{p+i*16}]' for i in range(2)]
        keys=[f' vpshufb {v(16+i)}, {v(18+i)}, [rip+masks+64]' for i in range(2)]
        keys+=[f' vpshufb {v(x+i)}, {v(18+i)}, [rip+masks+0]' for i in range(2)]
    elif kind==5:
        # Two independent key operands held in registers, shared masks in memory.
        loads=[f' vmovdqu64 zmm{18+i}, [rdx+{p+i*16}]' for i in range(2)]
        keys=[f' vmovdqa64 {v(x+i)}, [rip+masks+{64*i}]' for i in range(2)]
        keys+=[f' vpermb {v(16+i)}, {v(x+1)}, {v(18+i)}' for i in range(2)]
        keys+=[f' vpermb {v(18+i)}, {v(x)}, {v(18+i)}' for i in range(2)]
        x,swap=18,x
    else:raise ValueError(kind)
    if kind!=5:swap=18
    if kind==3:
        # First two key reads can write x after the corresponding
        # second shuffle, before stores consume 16:17.
        keys=[s.replace(v(16+i),v(x+i)) for i,s in enumerate(keys[:2])]+[s.replace(v(x+i),v(16+i)) for i,s in enumerate(keys[2:])]
        z.insert(20,keys.pop(1));z.insert(18,keys.pop(0))
        hi,lo=x,16
    else:hi,lo=16,x
    mix(z,[[j] for j in loads],pos,gap)
    z+=keys
    z+=[f' vpshufb {v(swap+i)}, {v(2*b+i)}, [rip+masks+128]' for i in range(2)]
    for i in range(2):
        z+=[f' vgf2p8mulb {v(swap+i)}, {v(swap+i)}, {v(hi+i)}',
            f' vgf2p8mulb {v(2*b+i)}, {v(2*b+i)}, {v(lo+i)}']
    z+=[f' vpxord {v(2*b+i)}, {v(2*b+i)}, {v(swap+i)}' for i in range(2)]
    return z
def wide2(j,k):
    # 16 live states, eight prefetched vectors. The third gather waits.
    t=[]
    masks=[' vmovdqa64 zmm18, [rip+masks+0]',' vmovdqa64 zmm19, [rip+masks+64]']
    if k in (10,11):t+=masks
    if k==12:
        t+=[f' vmovdqa64 {v(30+i)}, [rdx+{256+16*j+64*i}]' for i in range(2)]
    for p in range(4):
        if k in (10,11):
            a=[j+2*p,j+2*p+1]
            if k==11:t+=[f' vmovdqu64 {v(30+i)}, [rdx+{256+16*x}]' for i,x in enumerate(a)]
        else:
            a=[j+p,j+4+p]
            t+=[f' vmovdqa64 {v(18+i)}, [rip+dsel+{128*p+64*i}]' for i in range(2)]
        for i,x in enumerate(a):
            key=v(30+i) if k in (11,12) else f'[rdx+{256+16*(x if k==10 else x-p)}]'
            t+=[f' vpermb {v(16+i)}, zmm19, {key}',f' vpermb {v(28+i)}, zmm18, {key}']
        for i,x in enumerate(a):
            tmp=v(30+i) if k!=12 else v(18+i)
            t+=[f' vpshufb {tmp}, {v(x)}, [rip+masks+128]',
                f' vgf2p8mulb {tmp}, {tmp}, {v(16+i)}',
                f' vgf2p8mulb {v(x)}, {v(x)}, {v(28+i)}',
                f' vpxord {v(x)}, {v(x)}, {tmp}']
    return t

def small2(j,kind):
    # Four temporaries suffice with one resident mask pair or aligned keys.
    t=[]
    if kind in (20,21,22):
        t+=[' vmovdqa64 zmm18, [rip+masks+0]',' vmovdqa64 zmm19, [rip+masks+64]']
        for x in range(j,j+8):
            p=f'[rdx+{256+16*x}]'
            if x>=13 and kind!=22:
                t+=diag(16+x,1)
                continue
            if kind in (20,22):
                t+=[f' vmovdqu64 zmm16, {p}',' vpermb zmm17, zmm19, zmm16',' vpermb zmm16, zmm18, zmm16',
                    f' vgf2p8mulb zmm16, {v(x)}, zmm16',f' vpshufb {v(x)}, {v(x)}, [rip+masks+128]',
                    f' vgf2p8mulb {v(x)}, {v(x)}, zmm17',f' vpxord {v(x)}, {v(x)}, zmm16']
            else:
                t+=[f' vpermb zmm16, zmm19, {p}',f' vpermb zmm17, zmm18, {p}',
                    f' vgf2p8mulb zmm17, {v(x)}, zmm17',f' vpshufb {v(x)}, {v(x)}, [rip+masks+128]',
                    f' vgf2p8mulb {v(x)}, {v(x)}, zmm16',f' vpxord {v(x)}, {v(x)}, zmm17']
        return t
    for i in range(j,j+8,4):
        t.append(f' vmovdqa64 zmm19, [rdx+{256+16*i}]')
        for x in range(i,i+4):
            p=128*(x-i)
            t+=[f' vmovdqa64 zmm16, [rip+dsel+{p+64}]',f' vmovdqa64 zmm17, [rip+dsel+{p}]',
                ' vpermb zmm16, zmm16, zmm19',' vpermb zmm17, zmm17, zmm19',
                f' vpshufb zmm18, {v(x)}, [rip+masks+128]',
                ' vgf2p8mulb zmm18, zmm18, zmm16',f' vgf2p8mulb {v(x)}, {v(x)}, zmm17',
                f' vpxord {v(x)}, {v(x)}, zmm18']
    return t
def rename(a,count):
    # Eliminate state copies by swapping logical names with the retired
    # pair of input registers. Undo that permutation in the first flip.
    perm=list(range(32))
    def sub(line):
        return re.sub(r'([xz]mm)(\d+)',lambda m:m[1]+str(perm[int(m[2])]),line)
    k=a.index('5:')+1
    result=[]
    n=0
    for line in a[:k]:
        m=re.fullmatch(r' vmovdqa64 zmm(\d+), zmm(\d+)',line)
        if m and n<2*count:
            i,j=map(int,m.groups())
            assert i==n
            perm[i],perm[j]=perm[j],perm[i]
            n+=1
        else:result.append(sub(line))
    assert n==2*count
    idx=[i for i in range(k,len(a)) if a[i].startswith(' vshufi32x4')][:32]
    assert all('prefetch' in a[i] or i in idx for i in range(k,idx[-1]+1))
    order=[]
    for g in range(24,-1,-8):
        order.extend(sub(a[i]) for i in idx[g:g+4])
        order.extend(a[i] for i in idx[g+4:g+8])
        assert all(perm[i]<g//2 or perm[i]>=g//2+4 for i in range(g//2))
    end=a[k:]
    for i,x in zip(idx,order):end[i-k]=x
    return result+end

def transform(label):
    flags=label.split('_')
    def val(f,d=0):return next((int(x[len(f):]) for x in flags if re.fullmatch(f+r'\d+',x)),d)
    a=r[:]
    if 'd' in flags:
        seam=a.index(' lea r13,[rcx+256]')
        orig=a[:seam]
        hint=[(i,x) for i,x in enumerate(orig) if 'prefetch' in x]
        rows,work=group([x for x in orig if 'prefetch' not in x and '#' not in x])
        assert len(work)==20
        local=[];levels=[]
        for b in range(8):
            k=next(i for i,x in enumerate(rows) if x.startswith(' vpxord zmm16, zmm'+str(2*b)+','))
            local.append(rows[k:k+24])
            assert local[-1][-1][-5:] in ('zmm23','zmm27','zmm31')
            k=rows.index(f' vpxord zmm{2*b+1}, zmm{2*b+1}, zmm{2*b}')
            levels.append(rows[k:k+(9 if b%2 else 3)])
        seq=local[0][:]
        for b in range(8):
            z=pair(2*b,val('m'))+levels[b]
            # Retiring b leaves four temps plus an incoming slot. Apply
            # the diagonal immediately, or defer it until after the next local.
            if b<7:
                l=local[b+1]
                if val('h'):
                    z=overlap(b,l,val('h'),val('a'),val('b',4),0)+levels[b]
                elif val('late'):
                    z=l+z
                else:z+=l
            if b==7 and val('end'):
                z=small2(0,22)[:2+14]+levels[7]
                z=[re.sub(r'zmm([01])\b',lambda m:v(14+int(m[1])),x).replace('[rdx+256]','[rdx+224]').replace('[rdx+272]','[rdx+240]') for x in z]
            if b<5:
                w=work[4*b:4*b+4]
                if val('split'):
                    w=[part for g in w for part in (g[:4],g[4:])]
                if val('bridge'):
                    # Allow the final lanes to arrive during key expansion.
                    assert len(w)==8
                    end=len(z)
                    for j in range(7,-1,-1):
                        t=min(end,val('s')*j+val('bridge')*max(0,j-val('cut',4)))
                        z[t:t]=w[j]
                else:mix(z,w,val('p'),val('s',5))
            seq+=z
        for i,x in hint:seq.insert(i,x)
        a=seq+a[seam:]
    if val('q') or val('g') or val('wide'):
        start=a.index(' vmovdqa64 zmm18, [rip+masks+0]',a.index('5:'))
        # Reposition only the last four index and insert groups.
        first=a.index(' movzx eax,WORD PTR [r13+64]')
        k=min(first,start)
        hint=[(i,x) for i,x in enumerate(a[k:]) if 'prefetch' in x]
        rows,work=group([x for x in a[k:] if 'prefetch' not in x])
        assert len(work)==4
        seq=rows
        if val('q') or val('wide'):
            startidx=0
            for j in (0,8):
                i=seq.index(' vmovdqa64 zmm18, [rip+masks+0]',startidx)
                end=seq.index(f' vpxord zmm{j+7}, zmm{j+7}, zmm17',i)+1
                f=val('q')
                if j==0 and val('wide'):parts=wide2(j,val('wide'))
                elif f>=20:parts=small2(j,f)
                elif f:parts=[x for b in range(16+j,24+j,2) for x in pair(b,f)]
                else:parts=seq[i:end]
                seq[i:end]=parts
                startidx=i+len(parts)
                if j==0 and val('wide'):earliest=startidx
        if not val('wide'):earliest=0
        if val('splitq'):work=[part for g in work for part in (g[:4],g[4:])]
        mix(seq,work,earliest+val('u'),val('g',24))
        for i,x in hint:seq.insert(i,x)
        a=a[:k]+seq
    if val('q')==22:assert val('x')&2
    if val('x'):
        def narrow(m):
            off=int(m[2])
            if val('x') & (1 if off<256 else 2):return f' vmovdqa32 xmm{m[1]}, [rdx+{off}]'
            return m[0]
        a=[re.sub(r' vmovdqu64 zmm(\d+), \[rdx\+(\d+)\]',narrow,x) for x in a]
    for phase,key in enumerate(('y','z')):
        if not val(key):continue
        assert val('x') & (1<<phase) and (val('q')==22 if phase else val('h')==5 and val('end'))
        start=a.index('5:')
        for i,line in enumerate(a):
            if (i>start)!=bool(phase):continue
            if val(key)==1:
                a[i]=line.replace('vpermb','vpermw').replace('masks+0]','wordsel+0]').replace('masks+64]','wordsel+64]')
            elif val(key)==2:
                if 'vmovdqa32' in line and '[rdx+' in line:a[i]=line.replace('vmovdqa32 xmm','vbroadcasti32x4 zmm').replace('[rdx+', 'XMMWORD PTR [rdx+')
                if 'vpermb' in line:
                    q,m,b=line.split(', ')
                    a[i]=q.replace('vpermb','vpshufb')+', '+b+', '+m
    if val('f'):
        # Reschedule the first eight groups (two parallel input blocks).
        # The third block still overlaps D2, with the original clamp.
        k=a.index('5:')+1
        rest=a[k:]
        first=rest.index(' movzx eax,WORD PTR [r13+64]')
        t=rest[:first]
        hint=[(i,x) for i,x in enumerate(t) if 'prefetch' in x]
        core,w=group([x for x in t if 'prefetch' not in x])
        assert len(w)==8
        if val('order')==1:w=w[::2]+w[1::2]
        if val('order')==2:w=[w[i] for i in (0,2,1,3,4,6,5,7)]
        shift=val('dist')
        gap=val('f')
        if shift:
            for j in reversed(range(8)):
                pos=min(val('lead',56)+j*gap,len(core))
                core[pos:pos]=w[j][4:]
                core[max(0,pos-shift):max(0,pos-shift)]=w[j][:4]
            assert shift<gap and val('lead',56)+7*gap<=len(t)-64-len(hint)
        else:mix(core,w,val('lead',56),gap)
        for i,x in hint:core.insert(i,x)
        a=a[:k]+core+rest[first:]
    if val('n'):a=rename(a,val('n'))
    return a

def model(a):
    boundary=set(range(16))|set(range(20,32))
    live=boundary.copy()
    h=Counter()
    for row in reversed(a):
        ids=list(map(int,re.findall(r'[xz]mm(\d+)',row)))
        if ids and 'vmovntdq' not in row:
            d=ids.pop(0)
            live.discard(d)
            if 'vpternlog' in row:ids.append(d)
        live.update(ids)
        h[len(live)]+=1
    assert live==boundary
    cnt=Counter(x.split()[0] for x in ops(a))
    slots=[i for i,x in enumerate(a) if 'vinserti32x4' in x]
    keys=[i for i,x in enumerate(a) if '[rdx+' in x and 'prefetch' not in x]
    exp=[i for i,x in enumerate(a) if 'vperm' in x]
    print(label,'permute_near8',sum(any(abs(k-s)<=8 for s in slots) for k in exp),'peak',max(h),'mean',round(sum(k*n for k,n in h.items())/len(a),3),'at32',h[32],
          'ops',sum(cnt.values()),'keyreads',len(keys),'near8',sum(any(abs(k-s)<=8 for s in slots) for k in keys),
          'inserts',cnt['vinserti32x4'],file=sys.stderr)
    assert cnt['vgf2p8mulb']==96 and cnt['vinserti32x4']==96 and cnt['vmovntdq']==32
release=sys.argv[1]=='release'
labels=sys.argv[2:] if release else sys.argv[1:]
defs=[];cases=[]
for i,label in enumerate(labels):
    name='diag_scan' if release else f'candidate{i}'
    a=transform(label)
    model(a)
    if label=='ref':name='rot_scan'
    else:
        print('.text\n.p2align 6\n.global '+name+'\n'+head.replace('rot_scan',name)+'\n1:\n'+'\n'.join(a)+'\n'+tail+'.size '+name+', .-'+name)
        defs.append(f'extern "C" Hand {name};')
    cases.append(f'case {i}:return run<{name}>(c,counts,setup);')
if not release:
    defs.append('constexpr int nc='+str(len(labels))+';\nconst char* names[]={'+','.join('"'+x+'"' for x in labels)+'};')
    Path('cases.inc').write_text('\n'.join(cases)+'\n')
    Path('variants.h').write_text('\n'.join(defs)+'\n')
print('.section .note.GNU-stack,"",@progbits')
