"""Use the mixed producer as the reference instruction stream."""
import io,contextlib,runpy,sys,re
from pathlib import Path
with contextlib.redirect_stdout(io.StringIO()):
    m=runpy.run_path('emit_mix.py')
globals().update({k:m[k] for k in 'lines asm out top rename term inc masks tight'.split()})
print(asm[:asm.index('.text')])
print('.balign 64\nsel:')
for j in range(4):
    for d in (0,2):
        print('.byte',','.join(str(j*16+4*(i//16)+d+i%2) for i in range(64)))
if any('root' in l for l in sys.argv[1:]):
    print('.balign 64\nroots:')
    mul=m['core']['mul']
    for x in range(256):
        a,b=next((a,b) for b in (0,1) for a in range(0,256,2) if mul(a,a)^a^(b*32)==x)
        print('.fill 32,2,'+str(a+256*(a^b)))
defs=['#pragma once']
cases=[]
def opt(k,d=0):
    return next((int(f[len(k):]) for f in flags if re.fullmatch(k+r'\d+',f)),d)
def restore(A):
    # Spill logical 31 only once. Register 8 becomes available
    # when the terminal cross factor is read directly from memory.
    dst='[rsi+1984]'
    rows=[' vmovdqa64 zmm8, '+dst]
    for i,s in enumerate(A):
        if dst in s:
            if s.startswith(' vmovdqa64'):
                if i==len(A)-1:rows.append(s.replace('zmm31','zmm8'))
                continue
            s=s.replace('vpxord zmm31,','vpxord zmm8,').replace(dst,'zmm8')
        s=s.replace('zmm31, zmm31,','zmm31, zmm8,')
        rows.append(s)
    return rows
def stagger(a,b,span):
    n=len(b)
    for j,x in reversed(list(enumerate(a))):
        b.insert(min(n,j*span//len(a)),x)
    return b
def wide(T):
    # 8 selectors, four samples per register. All memory operands aligned.
    at=next(i for i,s in enumerate(T) if 'vbroadcasti32x4' in s)
    if 'perm' not in flags and 'bw' not in flags:return T
    rows=T[:at]
    if 'load' in flags:
        assert 'perm' in flags
        start=min(len(rows),opt('a',8))
        rows[start:start]=[' vmovdqa64 zmm14, [rcx+0]',' vmovdqa64 zmm15, [rcx+64]']
    batch=opt('w',2)
    for start in range(0,8,batch):
        parts=[]
        for k in range(start,start+batch):
            a=k//2+4*(k%2)
            h=16+2*(k-start)
            if 'bw' in flags:
                r=[f' vbroadcasti32x4 zmm{h}, XMMWORD PTR [rcx+{16*k}]',
                   f' vpshufb zmm{h+1}, zmm{h}, zmm10',f' vpshufb zmm{h}, zmm{h}, zmm9']
            else:
                r=[f' vpermb zmm{h+i}, zmm{24+2*(k%4)+i}, [rcx+{(k//4)*64}]' for i in range(2)]
            if 'load' in flags:
                assert batch<=2
                r=[x.replace(f'[rcx+{(k//4)*64}]',f'zmm{14+k//4}') for x in r]
            r+=[f' vpshufb zmm{12+k-start}, zmm{a}, zmm11',
                f' vgf2p8mulb zmm{a}, zmm{a}, zmm{h}',
                f' vgf2p8mulb zmm{h+1}, zmm{h+1}, zmm{12+k-start}',
                f' vpxord zmm{a}, zmm{a}, zmm{h+1}',
                f' vmovdqa64 [r8+{64*k}], zmm{a}']
            parts.append(r)
        rows.extend(x for phase in zip(*parts) for x in phase)
    if opt('lead'):
        # Put the first four key products' selectors into dead registers
        # while the two terminal levels are still computing.
        assert batch==4 and 'perm' in flags and 'load' not in flags
        first=next(j for j,x in enumerate(rows) if 'vpermb' in x)
        part=[rename(x,lambda v:12+(v-16)//2 if v in (16,18,20,22) else v) for x in rows[first:first+4]]
        chunk=rows[first+4:first+28]
        def mapper(v):
            if v in (16,18,20,22):return 12+(v-16)//2
            if 12<=v<=15:return 16+(v-12)*2
            return v
        rows[first:first+28]=[rename(x,mapper) for x in chunk]
        pos=min(opt('lead'),first)
        rows[pos:pos]=part
    return rows

def breadth(rows):
    # Each 16-point half has independent butterfly subtrees. Keep a
    # butterfly together so the shared product temporary dies on time.
    pre=[(i,x) for i,x in enumerate(rows) if 'prefetcht0' in x]
    r=[x for x in rows if 'prefetcht0' not in x]
    pairs=[]
    def extract(start,n):
        grp=[]
        for i in range(n//2):
            part=[]
            if r[0].startswith(' vgf2'):part.extend((r.pop(0),r.pop(0)))
            assert r[0].startswith(' vpxord')
            part.append(r.pop(0))
            if n==2:part.extend((r.pop(0),r.pop(0)))
            grp.append(part)
        pairs.append((n,start,grp))
        if n>2:extract(start,n//2);extract(start+n//2,n//2)
    extract(0,16)
    assert not r
    result=[]
    size=opt('tree')
    for n,start,grp in sorted(pairs,key=lambda q:(q[1]//size,-q[0],q[1])):
        for p in grp:result.extend(p)
    for i,x in pre:result.insert(i,x)
    return result

def in_place(name,side,reverse):
    # (row,column,slot) with 8 x 8 x 4 vectors. Four terminal iterations
    # retire one column. Its eight 4-vector chunks become one new FFT row.
    # Next call exchanges row and column roles.
    def move(x):
        if 'prefetcht0' in x:x=re.sub(r'rdi\+(\d+)',lambda m:f'rdi+{int(m[1])+512*opt("i",12)-6144}',x)
        def fix(m):
            d=int(m[1])
            if 'rsi+' in x and not reverse:d=d//256*2048+d%256
            return '+'+str(d)+']'
        return re.sub(r'\+(\d+)\]',fix,x)
    topstep=2048 if reverse else 256
    extra=1792 if reverse else 0
    A=[move(x) for x in top(side)]
    cut=[i for i,x in enumerate(top(side)) if 'vmovdqa64 [rsi+' in x and '[rsi+1984]' not in x][15]+1
    def reg(i):return i-19 if i>=27 else i
    split='split' in flags
    extra_rows=[]
    if split:
        pivot=top(side).index(' vmovdqa64 [rsi+1984], zmm31')+1
        park=[move(f' vmovdqa64 [rsi+{j*64}], zmm{j}') for j in range(16,31)]
        reload=[move(f' vmovdqa64 zmm{j}, [rsi+{j*64}]') for j in range(16,31)]
        extra_rows=[rename(x,lambda v:v+16 if v<16 else 8) for x in A[pivot:cut]]
        A=[rename(x,lambda v:v^16) for x in A[:pivot]+park]+reload+A[cut:]
        cut=pivot+15
    if 'keep' in flags:
        A=A[:cut]+(reload if split else [])+[move(x) for x in restore(top(side)[-len(A)+cut+(15 if split else 0):])]
    if opt('tree'):
        assert not split and 'keep' in flags
        pivot=top(side).index(' vmovdqa64 [rsi+1984], zmm31')+1
        if 'right' not in flags:A[pivot:cut]=breadth(A[pivot:cut])
        if 'left' not in flags:A[cut+1:]=breadth(A[cut+1:])
    if opt('thin') or opt('place'):
        def adjust(a,offset):
            pre=[x for x in a if 'prefetcht0' in x]
            f=opt('thin',1)
            pre=[x for x in pre if (int(re.search(r'rdi\+(\d+)',x)[1])//64)%f==opt('lane')]
            rows=[x for x in a if 'prefetcht0' not in x]
            n=len(rows)
            start=opt('start',0)
            for i,x in reversed(list(enumerate(pre))):
                rows.insert(min(n,start+(i*opt('place',100)*n//(100*len(pre)))),x)
            return rows
        first=adjust(A[:cut],0)
        A=first+adjust(A[cut:],1)
        cut=len(first)
    print('.text\n.p2align 6\n.global '+name+'\n'+name+':')
    inc=m['inc'][:]
    if 'root' in flags:
        print(f' lea r11,[rip+roots+{side*8192}]')
        inc.append(' add r11,256')
    print(' mov eax,8')
    out([rename(x,reg) for x in masks])
    print(' test BYTE PTR [r9+27],1\n jnz 8f')
    def prepare(high):
        T=[rename(x,reg) for x in term(high)]
        T[:8]=[f' prefetchw [r8+{opt("p",1)*512+j*64}]' for j in range(8)]
        if reverse:
            for i in range(8,16):
                T[i]=re.sub(r'rdx\+(\d+)',lambda m:f'rdx+{int(m[1])//8}',T[i])
        return T
    def hints(t,small=False):
        if 'root' in flags:
            for j in range(4):
                at=next(i for i,row in enumerate(t) if 'vpbroadcastw' in row and f'[r9+{24+4*j}]' in row)
                k=t[at].split()[1].strip(',')
                assert 'vgf2p8mulb' in t[at+1]
                t[at:at+2]=[f' vgf2p8mulb {k}, zmm{4+j}, [r11+{64*j}]']
        step=opt('n',opt('s')) if small else opt('s')
        if step:
            p=t[:8]
            t=t[8:]
            for i in reversed(range(8)):t.insert(min(len(t),(opt('b',opt('h')) if small else opt('h'))+step*i),p[i])
        if opt('k'):
            t[8:8]=[f' prefetcht0 [rcx+{opt("k")*128+j*64}]' for j in (0,1)]
        return t
    selectors=[f' vmovdqa64 zmm{24+i}, [rip+sel+{64*i}]' for i in range(8)] if 'perm' in flags else []
    def preload():
        if 'pipe' in flags:out(prepare(0)[8:16])
    for high in range(2):
        if high:print('8:')
        out(selectors)
        preload()
        print(f' mov r10d,4\n jmp {4+high}f')
    print('.p2align 6\n1:')
    out(A[:cut])
    out([rename(x,reg) for x in masks])
    print(' test BYTE PTR [r9+27],1\n jnz 3f')
    for high in range(2):
        if high:print('3:')
        T=prepare(high)
        mix=hints(tight(T,high),True)
        tail=A[cut:]
        def narrow(t):
            return [x.replace('zmm12, zmm12, zmm8','zmm12, zmm12, [rip+cross]') for x in t]
        if split:
            out(stagger(extra_rows,narrow(mix[:]),opt('f',110))+inc)
        if 'keep' in flags or split:mix=narrow(mix)
        assert not regs_in(mix)&regs_in(tail)
        if split:assert not regs_in(narrow(mix))&regs_in(extra_rows)
        out(stagger(tail,mix,opt('g',128))+inc)
        if high and ('keep' in flags or split):out([' vmovdqa64 zmm8, [rip+cross]'])
        out(selectors)
        preload()
        print(f' add rdi,2048\n add rsi,{topstep}\n mov r10d,{2 if split else 3}\n.p2align 6\n{4+high}:')
        if 'pipe' in flags:
            assert opt('w')==4 and 'perm' in flags and 'root' not in flags and not opt('lead')
            rest=wide(T)
            work=rest[8:16]
            rest=rest[:8]+rest[16:]
            loads=[work[j].replace('rdx','r11') for j in (0,4,1,5,2,6,3,7)]
            pos=[i for i,x in enumerate(rest) if 'vmovdqa64 [r8+' in x]
            assert len(pos)==8
            for j in reversed(range(8)):
                rest.insert(pos[j]+1+(opt('late') if j<4 else 0),loads[j])
            if 'peel' not in flags:
                out([' lea r11,[rdx+64]',' cmp r10d,1',' cmove r11,rdx'])
                out(hints(rest)+inc)
                print(f' dec r10d\n jnz {4+high}b')
            else:
                out([' lea r11,[rdx+64]'])
                out(hints(rest)+inc)
                print(f' dec r10d\n cmp r10d,1\n jne {4+high}b')
                last=wide(T)
                out(hints(last[:8]+last[16:])+inc)
        else:
            out(hints(wide(T))+inc)
            print(f' dec r10d\n jnz {4+high}b')
        if not high:print(' jmp 6f')
    print('6:')
    if extra:print(f' add rdx,{extra}')
    print(' dec eax\n jnz 1b')
    # No old tile left to read. Complete the last new row.
    out([move(x) for x in top(side)])
    print(' vzeroupper\n ret')
def regs_in(t):return set(map(int,re.findall(r'zmm(\d+)','\n'.join(t))))
if sys.argv[1:2]==['release']:
    flags=sys.argv[2].split('_')
    for side in (0,1):
        for reverse in (False,True):
            in_place('phase'+str(side)+('r' if reverse else ''),side,reverse)
    print('.section .note.GNU-stack,"",@progbits')
    sys.exit(0)
for i,label in enumerate(sys.argv[1:]):
    flags=label.split('_')
    name='mixed' if label=='ref' else f'prod{i}_'
    if label!='ref':
        for side in (0,1):
            for r in (False,True):
                symbol=name+str(side)+('r' if r else '')
                defs.append(f'extern "C" Mixed {symbol};')
                in_place(symbol,side,r)
    defs.append('struct K'+str(i)+'''{
    static constexpr int slots=256;
    static HOT void produce(int side,const Rec* in,V* w,const U* key,Rec* dst,const Tw* t){
        if(side)drive_fft128(in,w);else drive_fft0(in,w);
        for(int g=4;g<4092;g+=8){
            if(side){
                PREFIX1(in+256*g,w,w,key+256*(g-4),dst+8*(g-4),t);
                PREFIX1r(in+256*(g+4),w,w,key+256*g,dst+8*g,t);
            }else{
                PREFIX0(in+256*g,w,w,key+256*(g-4),dst+8*(g-4),t);
                PREFIX0r(in+256*(g+4),w,w,key+256*g,dst+8*g,t);
            }
        }
        drive_emit(w,key+256*4088,dst+8*4088,524288,t);
        if(side)drive_fft128(in+256*4092,w);else drive_fft0(in+256*4092,w);
        drive_emit(w,key+256*4092,dst+8*4092,524288,t);
    }
};'''.replace('PREFIX',name))
    cases.append(f'case {i}:return encode<K{i},pmc>(c,acc);')
defs.append(f'constexpr int nc={len(cases)};\nconst char* names[]={{'+','.join('"'+x+'"' for x in sys.argv[1:])+'};')
Path('variants.h').write_text('\n'.join(defs)+'\n')
Path('cases.inc').write_text('\n'.join(cases)+'\n')
print('.section .note.GNU-stack,"",@progbits')
