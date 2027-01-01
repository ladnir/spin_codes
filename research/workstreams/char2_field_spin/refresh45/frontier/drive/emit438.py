"""Peach schedule for O=512, W=128. Emit SysV assembly, no runtime dispatch."""
B,S,last=8,64,5
import io
from contextlib import redirect_stdout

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

def lines(fn,*args):
    buf=io.StringIO()
    with redirect_stdout(buf):fn(*args)
    return buf.getvalue().splitlines()

def fft(shift):
    def block(start,j):
        gap=1<<(j-2)
        c=tw(j,shift+4*start)
        def mul(d,b):
            op('vgf2p8affineqb',d,b,f'QWORD PTR [rip+M+{8*c}]{{1to8}}','0')
        for a in range(start,start+gap):
            b=a+gap
            if j==6:
                if c:
                    op('vmovdqa64',b,mem('rdi',b))
                    mul(a,b)
                    xor(a,a,mem('rdi',a))
                    xor(b,a,b)
                else:
                    op('vmovdqa64',a,mem('rdi',a))
                    xor(b,a,mem('rdi',b))
            elif b==31:
                # zmm31 is the butterfly temporary. Keep its logical
                # coefficient in the last vector of the FFT destination.
                op('vmovdqa64',31,mem('rsi',31))
                mul(31,31)
                xor(a,a,31)
                xor(31,a,mem('rsi',31))
            else:
                if c:
                    mul(31,b)
                    xor(a,a,31)
                xor(b,b,a)
            if j==2:
                op('vmovdqa64',mem('rsi',a),a)
                op('vmovdqa64',mem('rsi',b),b)
            elif b==31:op('vmovdqa64',mem('rsi',31),31)
        if j>2:
            block(start,j-1)
            block(start+gap,j-1)
    name='drive_fft'+str(shift)
    start(name)
    print(' mov eax,8\n.p2align 6\n1:')
    rows=lines(block,0,6)
    slots=[k for k,x in enumerate(rows) if x.startswith(' vpxord')]
    for i in reversed(range(32)):
        rows.insert(slots[i*len(slots)//32],f' prefetcht0 [rdi+{6144+i*64}]')
    print(*rows,sep='\n')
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

def produce(high):
    for i in range(8):print(f' prefetchw [rdx+{3072+i*64}]')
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
        if high:op('vpshufb',16+i,4+i,30)
        op('vpbroadcastw',20+i,f'WORD PTR [r8+{24+4*i}]')
        op('vgf2p8mulb',20+i,20+i,4+i)
        if high:op('vgf2p8mulb',16+i,16+i,27)
    for i in range(4):
        if high:op('vpternlogd',i,16+i,20+i,'0x96')
        else:xor(i,i,20+i)
        xor(4+i,i,4+i)
    for i in range(4):
        scale([i,i+4],'rsi',2*i,16)
        for k in (0,1):op('vmovdqa64',mem('rdx',2*i+k),i+4*k)
    print(' add rdi,64\n add rsi,128\n add rdx,rcx\n add r8,40')

def bottom():
    start('drive_emit')
    masks()
    # For y^2+y=x the high byte of y is Tr(x), constant across
    # each aligned group of 32 byte nodes. Cross factor = (32,1).
    print(' vmovdqa64 zmm27, [rip+cross]\n mov r9d,4\n4:\n mov eax,8\n test BYTE PTR [r8+27],1\n jnz 2f\n.p2align 6\n1:')
    produce(False)
    print(' dec eax\n jnz 1b\n jmp 3f\n.p2align 6\n2:')
    produce(True)
    print(' dec eax\n jnz 2b\n3:\n dec r9d\n jnz 4b')
    stop('drive_emit')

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


def diagonal(b,second=False):
    mask=22 if second else 28
    for k in range(2):
        off=256*second+32*b+16*k
        p=f'[rdx+{off}]'
        if off<=448:
            op('vpermb',18+k,mask+1,p)
            op('vpermb',16+k,mask,p)
        else:
            # A full-width memory operand would cross the packet boundary.
            op('vbroadcasti32x4',16+k,'XMMWORD PTR '+p)
            op('vpshufb',18+k,16+k,mask+1)
            op('vpshufb',16+k,16+k,mask)
    for k in range(2):
        op('vpshufb',20+k,2*b+k,'[rip+masks+128]' if second else 30)
        print(' # scheduling slot')
    for k in range(2):
        op('vgf2p8mulb',20+k,20+k,18+k)
        op('vgf2p8mulb',2*b+k,2*b+k,16+k)
    for k in range(2):xor(2*b+k,2*b+k,20+k)

def indices(b,lane,base):
    for k,reg in enumerate(['eax','r11d','r12d','r8d']):
        print(f' movzx {reg},WORD PTR [{base}+{32*b+8*lane+2*k}]')

def load(x,lane):
    for k,reg in enumerate(['rax','r11','r12','r8']):
        p=f'[rdi+{reg}*8]'
        if lane:op('vinserti32x4',x+k,x+k,'XMMWORD PTR '+p,str(lane))
        else:op('vmovdqa32','xmm'+str(x+k),p)

def local(b):
    x=24+4*b if b<2 else 16
    a=2*b
    for lane in range(4):
        if b>=2:indices(b,lane,'rcx')
        if lane==0:
            xor(20,a,a+1)
            op('vgf2p8affineqb',20,20,'QWORD PTR [rip+M+16]{1to8}','0')
        if lane==1:
            xor(22,a,20);xor(23,a+1,20)
        if b>=2:load(x,lane)
    xor(21,x+2,x+3)
    op('vgf2p8affineqb',21,21,'QWORD PTR [rip+M+16]{1to8}','0')
    xor(x,x,a);xor(x+1,x+1,a+1)
    xor(a,x,21);xor(a+1,x+1,21)
    xor(a,a,x+2);xor(a+1,a+1,x+3)
    xor(x+2,x+2,22);xor(x+3,x+3,23)
    for i in range(4):op('vshufi32x4',20+i,x+(i&2),x+(i&2)+1,['0x44','0xee'][i%2])
    for i in range(4):op('vshufi32x4',16+i,20+i//2,22+i//2,['0x88','0xdd'][i%2])
    for k in range(4):op('vmovntdq',mem('rsi',4*b+k),16+k)

def mix():
    stage(0,False);stage(1,False);flip()
    for j in range(2,5):stage(j,False)
    stage(5,True)
    for j in (4,3,2):stage(j,True)
    flip();stage(1,True);stage(0,True)
    for i in range(2):op('vmovdqa64',22+i,mem('rip+masks',i))
    for b in range(8):diagonal(b,True)

def refresh():
    diagonal(6);diagonal(7)
    # At a region seam r10 is at the last 16 KiB stripe of the
    # next region. Complete the current X loads before changing rdi.
    # Clamp the last packet's speculative route reads to itself.
    print(' lea r13,[rcx+256]\n cmp rbx,128\n cmove r13,rcx\n je 5f')
    print(' mov eax,ebx\n and eax,4095\n cmp eax,128\n jne 5f\n lea rdi,[r10-507904]\n5:')
    rows=lines(mix)
    # H and D2 occupy 0..23. Alternate the next two blocks in 24..31.
    for i in reversed(range(8)):
        pos=54*i
        rows[pos:pos]=lines(indices,i%2,i//2,'r13')+lines(load,24+4*(i%2),i//2)
    print(*rows,sep='\n')

def scan():
    start('drive_scan')
    print(' mov r10,[rsp+8]')
    for i in range(16):op('vmovdqa64',i,mem('r10',i))
    print(' push rbx\n push r12\n mov r10,[rsp+32]\n mov ebx,1048576\n push r13\n.p2align 6')
    for b in range(2):
        for lane in range(4):
            indices(b,lane,'rcx')
            load(24+4*b,lane)
    print('1:')
    for i in range(4):print(f' prefetcht0 [rcx+{256+i*64}]')
    for i in range(8):print(f' prefetcht0 [rdx+{1024+i*64}]')
    for b in range(8):
        if b==2:masks()
        local(b)
        if b>=2:diagonal(b-2)
    slots=lines(refresh)
    for i in reversed(range(32)):
        pos=170+i*10
        while slots[pos].startswith(' vpermb'):pos-=1
        slots.insert(pos,f' prefetcht1 [r10+{512*i}]')
    print(*slots,sep='\n')
    print(' add r10,16384\n add rsi,2048\n add rdx,512\n add rcx,256\n sub rbx,128\n jz 7f\n test ebx,4095\n jnz 1b')
    # Eight regions interleave by cache line. Skip to the next tile
    # after line seven, then wrap the last prefetch to the start.
    print(' lea r10,[rdi+64]\n mov eax,ebx\n and eax,32767\n cmp eax,4096\n jne 6f')
    print(' add r10,523776\n cmp ebx,4096\n jne 6f\n sub r10,16777216\n6:\n jmp 1b\n7:')
    print(' pop r13\n pop r12\n pop rbx\n mov r10,[rsp+8]')
    for i in range(16):op('vmovdqa64',mem('r10',i),i)
    stop('drive_scan')

print('.intel_syntax noprefix\n.section .rodata\n.balign 64\nM:')
for x in range(256):print('.quad',matrix(x))
print('masks:')
for d in (0,2):
    print('.byte',','.join(str(4*(i//16)+d+i%2) for i in range(64)))
print('.byte',','.join(str((i%16)^1) for i in range(64)))
print('cross: .fill 32,2,288')
fft(0)
fft(128)
bottom()
scan()
print('.section .note.GNU-stack,"",@progbits')
