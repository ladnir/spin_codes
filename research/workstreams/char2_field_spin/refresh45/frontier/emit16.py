"""Generate AVX512/GFNI code for an O-region, W-output quadratic-field encoder."""
import sys
O,W=map(int,sys.argv[1:])
assert O in (256,512) and W in (64,128)
B=W//16
S=W//2
last=S.bit_length()-2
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

def scale(src,base,offset,work):
    # Four independent keys in one 16-byte load per vector. Sources may alias results.
    for i,a in enumerate(src):
        op('vbroadcasti32x4',work+i,f'XMMWORD PTR [{base}+{16*(offset+i)}]')
    for i,a in enumerate(src):
        op('vpshufb',work+4+i,a,30)
        op('vpshufb',work+2+i,work+i,29)
        op('vpshufb',work+i,work+i,28)
    for i,a in enumerate(src):
        op('vgf2p8mulb',work+4+i,work+4+i,work+2+i)
        op('vgf2p8mulb',a,a,work+i)
    for i,a in enumerate(src):xor(a,a,work+4+i)

def masks():
    for i in range(3):op('vmovdqa64',28+i,mem('rip+masks',i))

def bottom():
    name='emit8'
    start(name)
    masks()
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
    if O==512:
        for i in range(4):
            op('vpshufb',16+i,4+i,30)
            op('vpbroadcastw',20+i,f'WORD PTR [r8+{24+4*i}]')
            op('vgf2p8mulb',20+i,20+i,4+i)
            op('vpbroadcastw',27,f'WORD PTR [r8+{26+4*i}]')
            op('vgf2p8mulb',16+i,16+i,27)
        for i in range(4):
            op('vpternlogd',i,16+i,20+i,'0x96')
            xor(4+i,i,4+i)
    for i in range(4):
        scale([i,i+4],'rsi',2*i,16)
        for k in (0,1):op('vmovdqa64',mem('rdx',2*i+k),i+4*k)
    print(' add rdi,64\n add rsi,128\n add rdx,rcx\n add r8,40\n dec eax\n jnz 1b')
    stop(name)
print('.intel_syntax noprefix\n.section .rodata\n.balign 64\nM:')
for x in range(256):print('.quad',matrix(x))
print('masks:')
for d in (0,2):
    print('.byte',','.join(str(4*(i//16)+d+i%2) for i in range(64)))
print('.byte',','.join(str((i%16)^1) for i in range(64)))
for shift in (0,128):top(shift)
bottom()

def const(j,f,i):
    bit=1<<(j-2)
    k=i%bit+2*(i//bit)*bit
    x=k//4*16+(k%4)*2+S*f
    def value(x):
        p=1
        for a in range(1<<j):p=mul(p,x^((a&~14)|((a&2)<<2)|((a&12)>>1)))
        return p
    den=value(1<<[0,3,1,2,4,5][j])
    num=value(x)
    return next(i for i in range(256) if mul(i,den)==num)

def diag(offset,block=None):
    for i in range(0,2*B,2):
        if block is None or i==block:scale([i,i+1],'rdx',offset+i,16)

def stage(j,forward):
    bit=1<<(j if j<2 else j-2)
    pairs=[]
    for i in range(B):
        a=i%bit+2*(i//bit)*bit
        pairs.append((a,a+bit))
    if j==last or not forward:
        for i,(a,b) in enumerate(pairs):xor(16+i if j==last else b,a,b)
    for i,(a,b) in enumerate(pairs):
        if j>=2:
            c=const(j,forward,i)
            if c:op('vgf2p8affineqb',16+i,16+i if j==last else b,f'QWORD PTR [rip+M+{8*c}]{{1to8}}','0')
        else:op('vgf2p8mulb',16+i,16+i if j==last else b,mem('r9',(6*forward+j)*8+i))
    for i,(a,b) in enumerate(pairs):
        if not(j>=2 and const(j,forward,i)==0):xor(a,a,16+i)
        if forward:xor(b,b,16+i if j==last else a)

def flip():
    for i in range(0,2*B,4):transpose(list(range(i,i+4)),list(range(16,20)))

def scan(name,early,gap):
    # rdi=tile base rsi=output rdx=keys rcx=packed offsets r8=R r9=H
    start(name)
    print(' mov r10,[rsp+8]')
    for i in range(2*B):op('vmovdqa64',i,mem('r10',i))
    masks()
    print(' push rbx\n push r12\n mov r10,[rsp+32]\n mov rbx,r8\n .p2align 6\n1:')
    gprs=['rax','r11','r12','r8']

    for b in range(B):
        for lane in range(4):
            line=4*b+lane
            pf=line*512 if O==512 else (line//2)*512+(line%2)*64
            print(f' prefetcht1 [r10+{pf}]')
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
    print(f' add r10,{B*4*O}')
    if not early:diag(0)
    else:
        for i in range(B+1-early,B):diag(0,2*i)
    stage(0,False);stage(1,False);flip()
    for j in range(2,last):stage(j,False)
    stage(last,True)
    for j in range(last-1,1,-1):stage(j,True)
    flip();stage(1,True);stage(0,True)
    diag(2*B)
    print(f' add rsi,{16*W}\n add rdx,{4*W}\n add rcx,{2*W}\n sub rbx,{W}\n jnz 1b\n pop r12\n pop rbx\n mov r10,[rsp+8]')
    for i in range(2*B):op('vmovdqa64',mem('r10',i),i)
    stop(name)
scan("carry2",2,1)
scan("carry3",3,1)
scan("carry0",0,0)
print('.section .note.GNU-stack,"",@progbits')
