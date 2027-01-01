"""Peach producer schedule generator. Parent FFT and terminal instruction lists."""
import re,runpy,io,contextlib
from pathlib import Path
with contextlib.redirect_stdout(io.StringIO()):
    core=runpy.run_path('emit438.py')
lines=core['lines']
asm=Path('drive.S').read_text()
print(asm[:asm.index('.text')])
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
def tight(T,high):
    # 0..7 samples, 8..11 masks and 12..15 transient products.
    # Reuse the four transpose temporaries for each layer of the FFT.
    rows=T[:32]
    rows=[rename(x,lambda i:i if i<16 else 12+(i-16)%4) for x in rows]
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
def in_place(name,side,reverse):
    # (row,column,slot) with 8 x 8 x 4 vectors. Four terminal iterations
    # retire one column. Its eight 4-vector chunks become one new FFT row.
    # Next call exchanges row and column roles.
    def move(x):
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
    print('.text\n.p2align 6\n.global '+name+'\n'+name+':')
    print(' mov eax,8')
    out([rename(x,reg) for x in masks])
    print(' test BYTE PTR [r9+27],1\n jnz 8f')
    def prepare(high):
        T=[rename(x,reg) for x in term(high)]
        T[:8]=[f' prefetchw [r8+{512+j*64}]' for j in range(8)]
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
        tail=A[cut:]
        # Check the register partition before merging the two schedules.
        regs=lambda part:{int(x) for row in part for x in re.findall(r'zmm(\d+)',row)}
        assert regs(tail)==set(range(16,32))
        assert regs(mix)==set(range(16))-({8} if not high else set())
        assert len(tail)==(131 if side else 134)
        size=len(mix)
        for i,x in reversed(list(enumerate(tail))):
            mix.insert(min(size,i*128//len(tail)),x)
        out(mix+inc)
        print(f' add rdi,2048\n add rsi,{topstep}\n mov r10d,3\n.p2align 6\n{4+high}:')
        out(T+inc)
        print(f' dec r10d\n jnz {4+high}b')
        if not high:print(' jmp 6f')
    print('6:')
    if extra:print(f' add rdx,{extra}')
    print(' dec eax\n jnz 1b')
    # No old tile left to read. Complete the last new row.
    out(A)
    print(' vzeroupper\n ret')

for side in (0,1):
    for reverse in (False,True):
        in_place('mixed'+str(side)+('r' if reverse else ''),side,reverse)
print('.section .note.GNU-stack,"",@progbits')
