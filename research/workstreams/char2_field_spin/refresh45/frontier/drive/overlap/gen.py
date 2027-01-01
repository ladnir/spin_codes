"""Peach producer schedule generator. Parent FFT and terminal instruction lists."""
import re,sys,runpy,io,contextlib
from pathlib import Path
with contextlib.redirect_stdout(io.StringIO()):
    core=runpy.run_path('emit438.py')
lines=core['lines']
opts=sys.argv[1:]
asm=Path('drive.S').read_text()
print(asm[:asm.index('.text')])
defs=['#pragma once']
cases=[]
def out(rows):print('\n'.join(rows))
def top(side):
    rows=lines(core['fft'],128*side)
    return rows[rows.index('1:')+1:rows.index(' add rdi,2048')]
def rename(row,reg):
    return re.sub(r'zmm(\d+)',lambda m:'zmm'+str(reg(int(m[1]))),row)
def term(high):
    rows=lines(core['produce'],high)[:-4]
    return [re.sub(r'\br(di|si|dx|8)\b',lambda m:{'rdi':'rdx','rsi':'rcx','rdx':'r8','r8':'r9'}[m[0]],v).replace('add r8,rcx','add r8,524288') for v in rows]
inc=[' add rdx,64',' add rcx,128',' add r8,524288',' add r9,40']
masks=lines(core['masks'])+[' vmovdqa64 zmm27, [rip+cross]']
print('roots:')
mul=core['mul']
for x in range(256):
    a,b=next((a,b) for b in (0,1) for a in range(0,256,2) if mul(a,a)^a^(b*32)==x)
    print('.fill 32,2,'+str(a+256*(a^b)))
decl='const Rec*,V*,const V*,const U*,Rec*,const Tw*'
def permute(T,kind):
    # Per-key memory permits a full VPERMB as long as there are four keys
    # left in the terminal iteration. Later keys use the original broadcast.
    rows=[]
    use0=use1=False
    for x in T:
        m=re.search(r'vbroadcasti32x4 zmm(1[67]), XMMWORD PTR \[rcx\+(\d+)\]',x)
        if m:
            k,off=map(int,m.groups())
            use=off<=64 if kind=='p' else True
            if k==16:use0=use
            else:use1=use
            if use:
                rows.extend([f' vpermb zmm{k+2}, zmm10, [rcx+{off}]',f' vpermb zmm{k}, zmm9, [rcx+{off}]'])
                continue
        if x.startswith(' vpshufb') and ', zmm16,' in x and use0:continue
        if x.startswith(' vpshufb') and ', zmm17,' in x and use1:continue
        rows.append(x)
    return rows
def early(T,start,groups):
    extra=[12,13,14,15,20,21,22,23]
    source=[x for x in T if 'vbroadcasti32x4' in x][:groups]
    preload=[]
    for j,x in enumerate(source):
        preload.append(x.replace('zmm'+str(16+j%2)+',',f'zmm{extra[j]},'))
        at=T.index(x)
        T[at]=''
        hits=0
        for n in range(at+1,len(T)):
            if not T[n].startswith(' vpshufb') or f', zmm{16+j%2},' not in T[n]:continue
            T[n]=T[n].replace(f', zmm{16+j%2},',f', zmm{extra[j]},')
            hits+=1
            if hits==2:break
        assert hits==2
    for j,x in reversed(list(enumerate(preload))):
        T.insert(start+j*2,x)
    return [x for x in T if x]
def tight(T,high):
    # 0..7 samples, 8..11 masks and 12..15 transient products.
    # Only two low bits index a temporary. When bit 1 splits
    # the butterfly, exchange register bits 1 and 2 instead.
    def map4(j):
        return lambda i:i if i<16 else 12+(i-16)%4
    rows=T[:32]
    rows=[rename(x,map4(0)) for x in rows]
    for bit in (2,1):
        idx=[k for k in range(8) if not k&bit]
        for j,k in enumerate(idx):
            off=0 if bit==2 else 8+8*((k%4)//2)
            rows.append(f' vgf2p8affineqb zmm{12+j}, zmm{k+bit}, QWORD PTR [r9+{off}]{{1to8}}, 0')
        for j,k in enumerate(idx):
            rows+= [f' vpxord zmm{k}, zmm{k}, zmm{12+j}',f' vpxord zmm{k+bit}, zmm{k+bit}, zmm{k}']
    for i in range(4):
        if high:rows.append(f' vpshufb zmm12, zmm{4+i}, zmm11')
        rows.append(f' vpbroadcastw zmm13, WORD PTR [r9+{24+4*i}]')
        rows.append(f' vgf2p8mulb zmm13, zmm13, zmm{4+i}')
        if high:
            rows.append(' vgf2p8mulb zmm12, zmm12, zmm8')
            rows.append(f' vpternlogd zmm{i}, zmm12, zmm13, 0x96')
        else:rows.append(f' vpxord zmm{i}, zmm{i}, zmm13')
        rows.append(f' vpxord zmm{4+i}, zmm{i}, zmm{4+i}')
    for k in range(8):
        a=k//2+4*(k%2)
        rows.extend([f' vbroadcasti32x4 zmm12, XMMWORD PTR [rcx+{16*k}]',
          f' vpshufb zmm13, zmm{a}, zmm11',
          ' vpshufb zmm14, zmm12, zmm10',
          ' vpshufb zmm12, zmm12, zmm9',
          ' vgf2p8mulb zmm13, zmm13, zmm14',
          f' vgf2p8mulb zmm{a}, zmm{a}, zmm12',
          f' vpxord zmm{a}, zmm{a}, zmm13',
          f' vmovdqa64 [r8+{64*k}], zmm{a}'])
    return rows
def simple(name,side,depth,pf,pw,kind):
    # The high eight live FFT vectors are disjoint from terminal
    # registers 0..7,16..23 and four coefficient vectors in 8..11.
    def move(x):
        if 'prefetcht0' in x:
            return re.sub(r'\+(\d+)\]',lambda m:'+'+str(int(m[1])-6144+pf*512)+']',x)
        return x
    A=[move(x) for x in top(side)]
    cut=len(A)
    wide=kind in ('w','s','g')
    if depth:
        cut=[i for i,x in enumerate(A) if 'vmovdqa64 [rsi+' in x and '[rsi+1984]' not in x][15 if wide else 23]+1
        assert min(int(v) for x in A[cut:] for v in re.findall(r'zmm(\d+)',x))>=(16 if wide else 24)
    print('.text\n.p2align 6\n.global '+name+'\n'+name+':')
    updates=inc[:]
    if kind in ('y','z'):
        print(f' lea r11,[rip+roots+{side*8192}]')
        updates.append(' add r11,256')
    print(' mov eax,8\n.p2align 6\n1:')
    if kind in ('y','z'):
        # Pointer already advanced for each terminal step.
        pass
    out(A[:cut])
    def reg(i):return i-19 if i>=27 else i
    out([rename(x,reg) for x in masks])
    print(' test BYTE PTR [r9+27],1\n jnz 4f')
    for high in range(2):
        if high:print('4:')
        T=[rename(x,reg) for x in term(high)]
        T[:8]=[f' prefetchw [r8+{pw*512+j*64}]' for j in range(8)] if pw else []
        if kind in ('p','f'):T=permute(T,kind)
        if kind in ('k','l','m','n'):
            T=early(T,{'k':0,'l':12,'m':32,'n':55}[kind],4)
        if kind in ('y','z'):
            for j in range(4):
                at=T.index(f' vpbroadcastw zmm{20+j}, WORD PTR [r9+{24+j*4}]')
                T[at:at+2]=[f' vgf2p8mulb zmm{20+j}, zmm{4+j}, [r11+{j*64}]']
            if kind=='z':T=early(T,16,4)
        if depth:
            mix=tight(T,high) if wide else T[:]
            if kind=='s':T=mix[:]
            if kind=='g':mix+=updates+T
            size=len(mix)
            tail=A[cut:]
            for i,x in reversed(list(enumerate(tail))):
                mix.insert(min(size,i*depth//len(tail)),x)
            out(mix+updates)
        print(' mov r10d,'+str(4-int(bool(depth))-int(kind=='g'))+'\n.p2align 6\n2:')
        out(T+updates)
        print(' dec r10d\n jnz 2b')
        if not high:print(' jmp 3f')
    print('3:\n add rdi,2048\n add rsi,2048\n dec eax\n jnz 1b\n vzeroupper\n ret')
    print(name,'FFT instructions',len(A),'interleaved suffix',len(A)-cut,file=sys.stderr)

def in_place(name,side,reverse,depth,pf,pw,kind):
    # (row,column,slot) with 8 x 8 x 4 vectors. Four terminal iterations
    # retire one column. Its eight 4-vector chunks become one new FFT row.
    # Next call exchanges row and column roles.
    def move(x):
        def fix(m):
            d=int(m[1])
            if 'prefetcht0' in x:d+=pf*512-6144
            if 'rsi+' in x and not reverse:d=d//256*2048+d%256
            return '+'+str(d)+']'
        return re.sub(r'\+(\d+)\]',fix,x)
    topstep=2048 if reverse else 256
    extra=1792 if reverse else 0
    A=[move(x) for x in top(side)]
    cut=[i for i,x in enumerate(top(side)) if 'vmovdqa64 [rsi+' in x and '[rsi+1984]' not in x][15]+1
    def reg(i):return i-19 if i>=27 else i
    print('.text\n.p2align 6\n.global '+name+'\n'+name+':')
    print(' mov eax,8')
    out([rename(x,reg) for x in masks])
    print(' test BYTE PTR [r9+27],1\n jnz 8f')
    def prepare(high):
        T=[rename(x,reg) for x in term(high)]
        T[:8]=[f' prefetchw [r8+{pw*512+j*64}]' for j in range(8)]
        if reverse:
            for i in range(8,16):
                T[i]=re.sub(r'rdx\+(\d+)',lambda m:f'rdx+{int(m[1])//8}',T[i])
        return T
    for high in range(2):
        if high:print('8:')
        print(f' mov r10d,4\n jmp {4+high}f')
    print('.p2align 6\n1:')
    out(A[:cut])
    out([rename(x,reg) for x in masks])
    print(' test BYTE PTR [r9+27],1\n jnz 3f')
    for high in range(2):
        if high:print('3:')
        T=prepare(high)
        mix=tight(T,high)
        if kind=='j':mix+=inc+mix
        if kind=='h':T=mix[:]
        if kind=='o':T=early(T,44,4)
        if kind=='r':T=permute(T,'p')
        tail=A[cut:]
        size=len(mix)
        for i,x in reversed(list(enumerate(tail))):
            mix.insert(min(size,i*depth//len(tail)),x)
        out(mix+inc)
        print(f' add rdi,2048\n add rsi,{topstep}\n mov r10d,{2 if kind=="j" else 3}\n.p2align 6\n{4+high}:')
        out(T+inc)
        print(f' dec r10d\n jnz {4+high}b')
        if not high:print(' jmp 6f')
    print('6:')
    if extra:print(f' add rdx,{extra}')
    print(' dec eax\n jnz 1b')
    out(A)
    print(' vzeroupper\n ret')
def variant(i,label):
    if label=='ref':return 256,'''
        for(int g=0;g<4096;g+=4){
            if(side)drive_fft128(in+256*g,w);else drive_fft0(in+256*g,w);
            drive_emit(w,key+256*g,dst+8*g,524288,t);
        }'''
    name=f'mix{i}_'
    for side in range(2):
        n=name+str(side)
        defs.append(f'extern "C" void {n}({decl});')
        depth,pf,pw=(list(map(int,label[1:].split('_')))+[12,6])[:3] if '_' not in label else map(int,label[1:].split('_'))
        if label[0] in 'ijhor':
            defs.append(f'extern "C" void {n}r({decl});')
            in_place(n,side,False,depth,pf,pw,label[0])
            in_place(n+'r',side,True,depth,pf,pw,label[0])
        else:simple(n,side,depth,pf,pw,label[0])
    if label[0] in 'ijhor':
        return 256,f'''
        if(side)drive_fft128(in,w);else drive_fft0(in,w);
        for(int g=4;g<4092;g+=8){{
            if(side){{
                {name}1(in+256*g,w,w,key+256*(g-4),dst+8*(g-4),t);
                {name}1r(in+256*(g+4),w,w,key+256*g,dst+8*g,t);
            }}else{{
                {name}0(in+256*g,w,w,key+256*(g-4),dst+8*(g-4),t);
                {name}0r(in+256*(g+4),w,w,key+256*g,dst+8*g,t);
            }}
        }}
        drive_emit(w,key+256*4088,dst+8*4088,524288,t);
        if(side)drive_fft128(in+256*4092,w);else drive_fft0(in+256*4092,w);
        drive_emit(w,key+256*4092,dst+8*4092,524288,t);'''
    return 512,f'''
        if(side)drive_fft128(in,w);else drive_fft0(in,w);
        for(int g=4;g<4096;g+=4){{
            V* old=w+(g&4?0:256);
            V* next=w+(g&4?256:0);
            if(side){name}1(in+256*g,next,old,key+256*(g-4),dst+8*(g-4),t);
            else {name}0(in+256*g,next,old,key+256*(g-4),dst+8*(g-4),t);
        }}
        drive_emit(w+256,key+256*4092,dst+8*4092,524288,t);'''
for i,label in enumerate(opts):
    slots,body=variant(i,label)
    defs.append(f'''struct K{i}{{
    static constexpr int slots={slots};
    static HOT void produce(int side,const Rec* in,V* w,const U* key,Rec* dst,const Tw* t){{{body}
    }}
}};''')
    cases.append(f'case {i}:return encode<K{i},pmc>(c,acc);')
defs.append(f'constexpr int nc={len(opts)};\nconst char* names[]={{'+','.join('"'+x+'"' for x in opts)+'};')
Path('variants.h').write_text('\n'.join(defs)+'\n')
Path('cases.inc').write_text('\n'.join(cases)+'\n')
print('.section .note.GNU-stack,"",@progbits')
