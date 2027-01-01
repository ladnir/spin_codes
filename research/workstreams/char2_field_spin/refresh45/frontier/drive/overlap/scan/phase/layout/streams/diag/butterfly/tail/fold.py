"""Reschedule only the producer. Keep k=1024 tile boundaries intact."""
from pathlib import Path
import re,sys
ro,code=Path('output.S').read_text().split('.text',1)
print(ro)
def opt(key,d=0):
    return next((int(x[len(key):]) for x in label.split('_') if re.fullmatch(key+r'\d+',x)),d)

def fuse(a,b,c):
    return f' vpternlogd zmm{a}, zmm{b}, zmm{c}, 0x96'
def strip_pf(rows):
    return [x for x in rows if 'prefetch' not in x],[(j,x) for j,x in enumerate(rows) if 'prefetch' in x]
def restore(rows,pf):
    for i,x in pf:rows.insert(i,x)
    return rows
def tree(rows,base,mask):
    if not mask:return rows
    a,pf=strip_pf(rows)
    def visit(lo,n,pending):
        gap=n//2
        fold=n>=4 and mask&(gap//2)
        r=[]
        for i in range(gap):
            src=lo+i
            dst=lo+i+gap
            if a[0].startswith(' vgf2'):
                r.append(a.pop(0))
                x=a.pop(0)
                assert x==f' vpxord zmm{src}, zmm{src}, zmm31'
                r.append(fuse(src,pending[src],31) if src in pending else x)
            else:assert src not in pending
            x=a.pop(0)
            assert x.startswith(' vpxord zmm'+str(dst if dst<31 else 8)+',')
            if not fold or i>=gap//2:r.append(x)
            if n==2:
                for _ in range(2):
                    x=a.pop(0)
                    assert x.startswith(' vmovdqa64 [rsi')
                    r.append(x)
        if n>2:
            l=visit(lo,gap,{})
            h=visit(lo+gap,gap,{lo+gap+i:lo+i for i in range(gap//2)} if fold else {})
            r+=h+l if fold else l+h
        return r
    q=visit(base,16,{})
    assert not a
    return restore(q,pf)
def term(rows,small=False):
    a,pf=strip_pf(rows)
    k=next(i for i,x in enumerate(a) if 'vgf2p8affineqb' in x)
    if opt('t')&(2 if small else 1):
        assert a[k+5]==' vpxord zmm2, zmm2, zmm0'
        assert a[k+9]==' vpxord zmm6, zmm6, zmm4'
        u=a[k+16:k+24]
        for j in (2,6):
            z=int(u[j].split('zmm')[-1])
            u[j]=fuse(j,j-2,z)
        a[k+16:k+24]=u[2:4]+u[0:2]+u[6:8]+u[4:6]
        del a[k+9],a[k+5]
    if not small and opt('t')&4 and not any('vpternlogd zmm0, zmm16, zmm20' in x for x in a):
        # Pair 1,3 with their incoming updates before overwriting 0,2.
        end=next(i for i,x in enumerate(a) if 'vpermb' in x)
        u=a[end-8:end]
        assert u[0]==' vpxord zmm0, zmm0, zmm20'
        u[2]=fuse(1,0,21)
        u[6]=fuse(3,2,23)
        a[end-8:end]=u[2:4]+u[0:2]+u[6:8]+u[4:6]
        for j in (1,3):
            a.remove(f' vpxord zmm{j}, zmm{j}, zmm{j-1}')
    if not small and opt('v'):
        for i in reversed(range(opt('v'))):
            sel=f'QWORD PTR [r9+{i*8}]'
            a=[x.replace(sel+'{1to8}',f'zmm{12+i}') for x in a]
            a.insert(opt('u',4),f' vpbroadcastq zmm{12+i}, {sel}')
    if not small and opt('l'):
        for i in range(2):
            s=f'[rcx+{64*i}]'
            a=[x.replace(s,f'zmm{9+i}') if x.startswith(' vpermb') else x for x in a]
            a.insert(opt('l')-1+i*opt('delta',1),f' vmovdqa64 zmm{9+i}, {s}')
    if not small and opt('f'):
        pf=[(i*opt('f')+opt('p'),x) for i,(_,x) in enumerate(pf)]
    return restore(a,pf)
def left(m):
    a=m[2].splitlines()
    j=next(i for i,x in enumerate(a) if x.startswith(' vmovdqa64 [rsi'))+1
    root=a[:j]
    if opt('r') and ' vpxord zmm16, zmm0, zmm16' in root:
        for k in range(opt('r')):
            root.remove(f' vpxord zmm{16+k}, zmm{k}, zmm{16+k}')
            root.append(f' vgf2p8affineqb zmm31, zmm{24+k}, QWORD PTR [rip+M+2024]{{1to8}}, 0')
            root.append(fuse(16+k,k,31))
            if k>=4 or not opt('m')&4:
                root.append(f' vpxord zmm{24+k}, zmm{24+k}, zmm{16+k}')
    return m[1]+'\n'.join(root+tree(a[j:],0,opt('m')))+'\n'
def narrow(m):
    def is_top(x):
        return '[rdi+' in x or '[rsi+' in x or any(i==8 or i>=16 for i in map(int,re.findall(r'zmm(\d+)',x)))
    a=m[2].splitlines()
    f=[x for x in a if is_top(x)]
    rest=[x for x in a if not is_top(x)]
    assert 'zmm8, [rsi+' in f[0]
    f=f[:1]+tree(f[1:],16,opt('m'))
    if opt('r') and ' vgf2p8affineqb zmm31, zmm24, QWORD PTR [rip+M+2024]{1to8}, 0' in f:
        for k in range(opt('r')):
            f.remove(f' vgf2p8affineqb zmm31, zmm{24+k}, QWORD PTR [rip+M+2024]{{1to8}}, 0')
            f.remove(f' vpxord zmm{16+k}, zmm{16+k}, zmm31')
            if k>=4 or not opt('m')&4:
                f.remove(f' vpxord zmm{24+k}, zmm{24+k}, zmm{16+k}')
    if opt('t')&2:
        # Same first two layers, with narrower temporary registers.
        rest=term(rest,True)
    n=len(rest)
    for j,x in reversed(list(enumerate(f))):
        rest.insert(min(n,j*opt('g',128)//len(f)),x)
    return m[1]+'\n'.join(rest)+'\n'
def tables():
    values=sorted({int(i)//8 for i in re.findall(r'\[rip\+M\+(\d+)\]',code)})
    print('.balign 64\naff:')
    for i in values:print((ro.split('M:\n')[1].splitlines()[i]+'\n')*8,end='')
    print('mul:')
    for i in values:print('.fill 64,1,'+str(i))
    return values
def change(m):
    v=int(m[3])//8
    k=values.index(v)*64
    if opt('a')==1:return f' vgf2p8affineqb {m[1]}, {m[2]}, [rip+aff+{k}], 0'
    return f' vgf2p8mulb {m[1]}, {m[2]}, [rip+mul+{k}]'
def emit(name):
    s='.text'+code.split('.section .note')[0]
    s,n=re.subn(r'(^1:\n)(.*?)(?=^ vmovdqa64 zmm9, \[rip\+masks\+0\])',left,s,flags=re.M|re.S)
    assert n==4
    s,n=re.subn(r'(^ jnz 3f\n|^3:\n)(.*?)(?=^ add rdx,64\n)',narrow,s,flags=re.M|re.S)
    assert n==8
    s,n=re.subn(r'(^[45]:\n)(.*?)(?=^ add rdx,64\n)',lambda m:m[1]+'\n'.join(term(m[2].splitlines()))+'\n',s,flags=re.M|re.S)
    assert n==8
    if opt('b'):
        s,n=re.subn(r'(prefetcht1 \[r8[^\]]*)\+1024\]',lambda m:m[1]+'+'+str(opt('b')*512)+']',s)
        assert n==128
    if opt('w'):
        s=s.replace('prefetcht1 [r8','prefetchw [r8')
    if opt('a'):
        s=re.sub(r' vgf2p8affineqb (zmm\d+), (zmm\d+), QWORD PTR \[rip\+M\+(\d+)\]\{1to8\}, 0',change,s)
    print(s.replace('output_',name))
    return name
release=sys.argv[1]=='release'
names=sys.argv[2:] if release else sys.argv[1:]
if any('_a' in x for x in names):values=tables()
defs=[];cases=[]
for i,label in enumerate(names):
    if label=='ref':key='output_'
    else:
        key=emit('quick_' if release else f'b{i}_')
        defs.append(f'extern "C" TileBatch {key}0,{key}1;')
    cases.append(f'case {i}:return bench<{key}0,{key}1>(z,c);')
if not release:
    defs.append('constexpr int nc='+str(len(names))+';\nconst char* names[]={'+','.join('"'+x+'"' for x in names)+'};')
    Path('variants.h').write_text('\n'.join(defs)+'\n')
    Path('cases.inc').write_text('\n'.join(cases)+'\n')
print('.section .note.GNU-stack,"",@progbits')
