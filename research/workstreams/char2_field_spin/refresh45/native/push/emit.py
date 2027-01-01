"""Generate SysV AVX-512/GFNI kernels. Each call handles four groups."""
def mul(a,b):
    x=0
    while b:
        if b&1:x^=a
        b>>=1
        a=(a<<1)^(283 if a&128 else 0)
    return x

def tw(j,x):
    n=d=1
    for a in range(1<<j):
        n=mul(n,x^a)
        d=mul(d,2**j^a)
    return next(i for i in range(256) if mul(i,d)==n)

def matrix(v):
    return sum(((mul(v,1<<j)>>i)&1)<<(8*(7-i)+j) for i in range(8) for j in range(8))

def start(name):
    print(f'.text\n.p2align 6\n.global {name}\n.type {name}, @function\n{name}:')
def stop(name):
    print(f' vzeroupper\n ret\n.size {name}, .-{name}')
def op(ins,*args):
    print(' '+ins+' '+', '.join('zmm'+str(x) if isinstance(x,int) else x for x in args))
def mem(r,i=0):
    return f'[{r}+{64*i}]'
def xor(a,b,c):
    op('vpxord',a,b,c)
def top(shift):
    name='fft'+str(shift)
    start(name)
    print(' mov eax,8\n.p2align 6\n1:')
    for i in range(31):op('vmovdqa64',i,mem('rdi',i))
    addr=mem('rdi',31)
    for j in range(6,1,-1):
        bit=1<<(j-2)
        for a in range(32):
            if a&bit:continue
            b=a+bit
            c=tw(j,shift+4*(a//(bit*2)*bit*2))
            if b==31:
                op('vmovdqa64',31,addr)
                if c:
                    op('vgf2p8affineqb',31,31,f'QWORD PTR [rip+M+{8*c}]{{1to8}}','0')
                    xor(a,a,31)
                xor(31,a,addr)
                addr=mem('rsi',31)
                op('vmovdqa64',addr,31)
            else:
                if c:
                    op('vgf2p8affineqb',31,b,f'QWORD PTR [rip+M+{8*c}]{{1to8}}','0')
                    xor(a,a,31)
                xor(b,b,a)
    for i in range(31):op('vmovdqa64',mem('rsi',i),i)
    print(' add rdi,2048\n add rsi,2048\n dec eax\n jnz 1b')
    stop(name)

def transpose(r,tmp):
    for i,(a,b) in enumerate(((0,1),(2,3))):
        for j in range(2):op('vshufi32x4',tmp[2*i+j],r[a],r[b],['0x44','0xee'][j])
    for i in range(4):op('vshufi32x4',r[i],tmp[i//2],tmp[2+i//2],['0x88','0xdd'][i%2])

def diagonal(i):
    # Pair of records. Register 0..7 carry unmixed words. 8..15 hold keys.
    for k in range(2):
        idx=2*i+k
        op('vpermb',8+idx,26,f'[rsi+{36*idx}]')
    for j in range(4):
        for k in range(2):
            idx=i*2+k
            op('vpshufb',16+2*j+k,8+idx,28+j)
        for k in range(2):
            idx=i*2+k
            src=i+4*k
            if j:
                op('vprord',src,src,'8')
            dst=16+2*j+k
            op('vgf2p8mulb',dst,dst,src)
    for k in range(2):
        op('vpternlogd',16+k,18+k,20+k,'0x96')
        xor(16+k,16+k,22+k)
    for j in range(2):
        for k in range(2):op('vpshufb',18+k,16+k,25-j)
        for k in range(2):xor(16+k,16+k,18+k)
    for k in range(2):
        op('vmovdqa64',mem('rdx',2*i+k),16+k)

def bottom():
    name='emit8'
    start(name)
    # workspace, keys, scratch, group stride in bytes, constant table
    for j in range(4):op('vmovdqa64',28+j,mem('rip+masks',j))

    for j in range(3):op('vmovdqa64',24+j,mem('rip+packm',j))
    print(f' mov eax,32\n.p2align 6\n1:')

    for j in range(2):
        for g in range(4):op('vmovdqa64',4*j+g,mem('rdi',(2*g+j)*32))
    for j in range(2): transpose(list(range(4*j,4*j+4)),list(range(16,20)))
    for bit in (2,1):
        for i in range(8):
            if i&bit:continue
            c=0 if bit==2 else 8+8*((i%4)//2)
            op('vgf2p8affineqb',16+i,i+bit,f'QWORD PTR [r8+{c}]{{1to8}}','0')
        for i in range(8):
            if not i&bit:
                xor(i,i,16+i);xor(i+bit,i+bit,i)
    for i in range(4):
        op('vpshufb',16+i,4+i,'[rip+swap]')
        op('vpbroadcastw',20+i,f'WORD PTR [r8+{24+4*i}]')
        op('vgf2p8mulb',20+i,20+i,4+i)
        op('vpbroadcastw',27,f'WORD PTR [r8+{26+4*i}]')
        op('vgf2p8mulb',16+i,16+i,27)
    for i in range(4):
        op('vpternlogd',i,16+i,20+i,'0x96')
        xor(4+i,i,4+i)
    for i in range(4):
        diagonal(i)
    print(f' add rdi,64\n add rsi,288\n add rdx,rcx\n add r8,40\n dec eax\n jnz 1b')
    stop(name)
print('.intel_syntax noprefix\n.section .rodata\n.balign 64\nM:')
for x in range(256):print('.quad',matrix(x))
print('masks:')
for i in range(4):print('.byte',','.join(str(4*i+(j%4)) for j in range(64)))
print('swap:\n.byte',','.join(str(i^1) for i in range(64)))
for shift in (0,128):top(shift)
print(".section .rodata\n.balign 64\npackm:")
for delta in [1,2]:print(".byte",",".join(str(i+delta if not i&delta else 128) for i in range(64)))
def loc(a,b):return (a%2+b%2)+3*(a//2+b//2)
print(".byte",",".join(str(9*k+loc(3-i,(i+r)%4)) for k in range(4) for r in range(4) for i in range(4)))
bottom()

def const(j,f,i):
    bit=1<<(j-2)
    k=i%bit+2*(i//bit)*bit
    x=k//4*16+(k%4)*2+64*f
    def value(x):
        p=1
        for a in range(1<<j):p=mul(p,x^((a&~14)|((a&2)<<2)|((a&12)>>1)))
        return p
    den=value(1<<[0,3,1,2,4,5][j])
    num=value(x)
    return next(i for i in range(256) if mul(i,den)==num)

def diag(offset,block=None):
    way=2
    for i in range(0,16,way):
        if block!=None and i!=block:continue
        n=min(16-i,way)
        for r in range(n):
            op('vpermb',16+r,26+(offset//16),f'[rdx+{36*(offset+i+r)}]')
        for j in range(4):
            for r in range(n):
                key=16+r
                tmp=16+(j+1)*n+r if j!=3 else key
                op('vpshufb',tmp,key,28+j)
            for r in range(n):
                source=i+r
                if j:
                    target=source if j==3 else 16+4*n+r
                    op('vprord',target,source,str(8*j))
                    source=target
                tmp=16+(j+1)*n+r if j!=3 else 16+r
                op('vgf2p8mulb',source if j==3 else tmp,tmp,source)
        for r in range(n):
            op('vpternlogd',i+r,16+n+r,16+2*n+r,'0x96')
            xor(i+r,i+r,16+3*n+r)

def stage(j,forward):
    bit=1<<(j if j<2 else j-2)
    pairs=[]
    for i in range(8):
        a=i%bit+2*(i//bit)*bit
        pairs.append((a,a+bit))
    if j==5 or not forward:
        for i,(a,b) in enumerate(pairs):xor(16+i if j==5 else b,a,b)
    for i,(a,b) in enumerate(pairs):
        if j>=2:
            c=const(j,forward,i)
            if c:op('vgf2p8affineqb',16+i,16+i if j==5 else b,f'QWORD PTR [rip+M+{8*c}]{{1to8}}','0')
        else:op('vgf2p8mulb',16+i,16+i if j==5 else b,mem('r9',(6*forward+j)*8+i))
    for i,(a,b) in enumerate(pairs):
        if not(j>=2 and const(j,forward,i)==0):xor(a,a,16+i)
        if forward:xor(b,b,16+i if j==5 else a)

def flip():
    for i in range(0,16,4):transpose(list(range(i,i+4)),list(range(16,20)))

def scan(name,early,gap):
    # rdi=tile base rsi=output rdx=keys rcx=packed offsets r8=R r9=H
    start(name)
    print(' mov r10,[rsp+8]')
    for i in range(16):op('vmovdqa64',i,mem('r10',i))
    for i in range(4):op('vmovdqa64',28+i,mem('rip+masks',i))
    op('vmovdqa64',26,'[rip+dual0]')
    op('vmovdqa64',27,'[rip+dual1]')
    print(' push rbx\n push r12\n mov r10,[rsp+32]\n mov rbx,r8\n .p2align 6\n1:')
    gprs=['rax','r11','r12','r8']

    for b in range(8):
        for lane in range(4):
            print(f' prefetcht1 [r10+{(4*b+lane)*512}]')
            for k,reg in enumerate(['eax','r11d','r12d','r8d']):
                print(f' movzx {reg},WORD PTR [rcx+{2*(b*16+4*lane+k)}]')
            if gap and lane==0:
                a,bq=2*b,2*b+1
                xor(20,a,bq)
                op('vgf2p8affineqb',20,20,'QWORD PTR [rip+M+16]{1to8}','0')
            if gap and lane==1:
                xor(22,a,20);xor(23,bq,20)
            for k,reg in enumerate(gprs):
                p=f'[rdi+{reg}*8]'
                if lane:op('vinserti32x4',16+k,16+k,'XMMWORD PTR '+p,str(lane))
                else:op('vmovdqa32','xmm'+str(16+k),p)
        a,bq=2*b,2*b+1
        if not gap:
            xor(20,a,bq)
            op('vgf2p8affineqb',20,20,'QWORD PTR [rip+M+16]{1to8}','0')
            xor(22,a,20);xor(23,bq,20)
        xor(21,18,19)
        op('vgf2p8affineqb',21,21,'QWORD PTR [rip+M+16]{1to8}','0')
        xor(16,16,a);xor(17,17,bq)
        xor(a,16,21);xor(bq,17,21)
        xor(a,a,18);xor(bq,bq,19)
        xor(18,18,22);xor(19,19,23)
        transpose(list(range(16,20)),list(range(20,24)))
        for k in range(4):op('vmovntdq',mem('rsi',4*b+k),16+k)

        if early and b>=early-1:diag(0,2*(b-early+1))
    print(' add r10,16384')
    if not early:diag(0)
    else:
        for i in range(9-early,8):diag(0,2*i)
    stage(0,False);stage(1,False);flip()
    for j in range(2,5):stage(j,False)
    stage(5,True)
    for j in [4,3,2]:stage(j,True)
    flip();stage(1,True);stage(0,True)
    diag(16)
    print(f' add rsi,2048\n add rdx,1152\n add rcx,256\n sub rbx,128\n jnz 1b\n pop r12\n pop rbx\n mov r10,[rsp+8]')
    for i in range(16):op('vmovdqa64',mem('r10',i),i)
    stop(name)
print('.section .rodata\n.balign 64')
for side in (0,1):
    print('dual%d:'%side)
    def idx(i,j):return (i%2+j%2)+3*(i//2+j//2)
    print('.byte',','.join(str(k*9+idx(i^(3 if side==1 else 0),((i+r)%4)^(3 if side==1 else 0))) for k in range(4) for r in range(4) for i in range(4)))

scan("carry2",2,1)
scan("carry3",3,1)
scan("carry0",0,0)
print('.section .note.GNU-stack,"",@progbits')
