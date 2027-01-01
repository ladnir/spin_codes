"""Emit specialized physical scratch layouts from the verified phase kernels."""
from pathlib import Path
import re,sys

prod=Path('phase.S').read_text()
scan=Path('spread.S').read_text()
drive=Path('drive.S').read_text()
print(prod[:prod.index('.text')])
emit=drive[drive.index('.global drive_emit'):drive.index('.size drive_emit')]+'.size drive_emit, .-drive_emit\n'
defs=['#pragma once']
cases=[]
def opt(flags,k,d):
    return next((int(f[len(k):]) for f in flags if re.fullmatch(k+r'\d+',f)),d)

def indirect(src,base,flags):
    # r8 points to the rotated slot zero. The other seven slots have
    # signed relative displacements. Preserve all SysV nonvolatiles.
    regs=['r11','r12','r13','r14','r15','rbp','rbx']
    saved=regs[1:]
    start=[' mov rax,[rsp+8]']+[' push '+r for r in saved]
    end=[' pop '+r for r in reversed(saved)]
    start.append(' add r8,rax')
    for i,reg in enumerate(regs,1):
        start.extend([f' lea {reg},[rax+{i*64}]',f' and {reg},448',f' sub {reg},rax'])
    def fix(m):
        i=int(m[1])//64
        r='' if not i%8 else '+'+regs[i%8-1]
        return f'[r8{r}+{512*(i//8)}]'
    x=re.sub(r'\[r8\+(\d+)\]',fix,src)
    x=x.replace(' mov eax,8\n','\n'.join(start)+'\n mov eax,8\n')
    assert x.count(' push r12')==4 and x.count(' vzeroupper')==4
    return x.replace(' vzeroupper','\n'.join(end)+'\n vzeroupper')

def rotate(label,name):
    flags=label.split('_')
    step=opt(flags,'r',1)
    span=opt(flags,'c',32)
    assert step in (1,2,3,4,5,6,7) and span in (2,4,8,16,32,64,128)
    n=8//(step&-step)
    assert n*span<=1024
    prefix=name+'_'
    # Slot i in producer run k goes to (i+k*step) mod 8. Every
    # destination line is still prefetched before the next run.
    small="ind" in flags
    for k in range(1 if small else n):
        base=f'{prefix}v{k}_'
        src=prod[prod.index('.text'):].split('.section .note')[0].replace('phase',base)
        def adjust(m):
            i=int(m[2])//64
            if i>=8:return m[0]
            return f'[{m[1]}+{64*((i+step*k)%8)}]'
        if small:print(indirect(src,base,flags))
        else:print(re.sub(r'\[(r8)\+(\d+)\]',adjust,src))
        typ='LayoutKernel' if small else 'Mixed'
        defs.append(f'extern "C" {typ} {base}0,{base}0r,{base}1,{base}1r;')
    k=n-1
    last=re.sub(r'\[(rdx)\+(\d+)\]',adjust,emit)
    print('.text\n.p2align 6\n'+last.replace('drive_emit',prefix+'end'))
    b=scan[scan.index('.text'):].split('.section .note')[0].replace('spread438',prefix+'scan')
    b=b.replace('and eax,4095','and eax,32767').replace('lea rdi,[r10-507904]','add rdi,524288')
    i=b.index(' lea r10,[rdi+64]')
    j=b.index('6:\n jmp 1b',i)
    b=b[:i]+''' mov eax,ebx
 shr eax,6
 neg eax
 add eax,64
 and eax,448
 lea r10,[rdi+rax]
 mov eax,ebx
 and eax,32767
 cmp eax,4096
 jne 6f
 add r10,524288
 cmp ebx,4096
 jne 6f
 sub r10,16777216
'''+b[j:]
    # Compute the low three line bits relative to the current slab.
    if span<=32:
        if span!=32:
            # Advance within the packet at each chunk boundary.
            for i in range(span,32,span):
                old=f' prefetcht1 [r10+{512*i}]'
                b=b.replace(old,turn(step).replace('rax','r14').replace('eax','r14d').replace('r11','r15')+'\n'+old)
        b=b.replace(' add r10,16384',turn(step)+'\n add r10,16384')
    else:
        b=b.replace(' add r10,16384',f' mov eax,ebx\n and eax,{4*span-1}\n cmp eax,128\n jne 8f\n'+turn(step)+'\n8:\n add r10,16384')
    if span<32:
        b=b.replace(' push r13',' push r13\n push r14\n push r15').replace(' pop r13',' pop r15\n pop r14\n pop r13')
    print(b)
    defs.append(f'''extern "C" {{
    decltype(drive_emit) {prefix}end;
    Hand {prefix}scan;
}}
struct {name} {{
    static constexpr int scratch_records=1048576,next=4;
    static constexpr auto scan={prefix}scan;
    static void pack(const uint16_t* route,uint16_t* dst){{
        for(int i=0;i<2097152;i++){{
            int p=route[i], b=p/4;
            dst[i]=64*b+8*((i/4096+b/{span}*{step})%8)+2*(p%4);
        }}
    }}
    template<bool side>
    static HOT void produce(const Rec* in,V* w,const U* key,Rec* dst,const Tw* t){{
        constexpr auto top=side?drive_fft128:drive_fft0;
        top(in,w);
        for(int start=0;start<1024;start+={n*span}){{''')
    for k in range(n):
        base=f'{prefix}v{0 if small else k}_'
        arg=','+str(64*(k*step%8)) if small else ''
        stop=f'std::min(1022,start+{(k+1)*span})' if k==n-1 else f'start+{(k+1)*span}'
        defs.append(f'''            for(int b=start+{k*span};b<{stop};b+=2){{
                (side?{base}1:{base}0)(in+1024*(b+1),w,w,key+1024*b,dst+32*b,t{arg});
                (side?{base}1r:{base}0r)(in+1024*(b+2),w,w,key+1024*(b+1),dst+32*(b+1),t{arg});
            }}''')
    defs.append(f'''        }}
        {prefix}end(w,key+1024*1022,dst+32*1022,524288,t);
        top(in+1024*1023,w);
        {prefix}end(w,key+1024*1023,dst+32*1023,524288,t);
    }}
}};''')

def turn(step):
    return f''' mov rax,r10
 sub rax,rdi
 lea r11,[rax+{step*64}]
 xor rax,r11
 and eax,448
 xor r10,rax'''

def generate(label,name):
    if label.startswith('r'):return rotate(label,name)
    flags=label.split('_')
    m,q,pad,extra,scale=[opt(flags,k,d) for k,d in zip('mqpes',[8,1,0,0,8])]
    assert m in (1,2,4,8) and q in (1,2,4,8,16,32) and scale in (1,2,4,8)
    stride=m*q+extra
    slab=1024//q*stride+pad
    total=slab*(256//m)
    assert total<=360448 and stride<=q*scale
    def col(b):return b//q*stride+b%q
    def row(j):return j//m*slab+(j%m)*q
    # Every block has eight aligned stores and a common address increment.
    assert len({row(j)+col(b) for b in range(1024) for j in range(8)})==8192
    assert (64*col(1023)+48)//scale<=65535
    base=name+'_'
    a=prod[prod.index('.text'):].split('.section .note')[0].replace('phase',base)
    if q>1:
        a=re.sub(r'(^'+base+r'[01]r?:\n)',r'\1 mov r11,[rsp+8]\n',a,flags=re.M)
        assert a.count(' mov r11,[rsp+8]')==4
    def store(mo):
        i=int(mo[2])//64
        t=mo[1]
        if i<8:return f'[{t}+{row(i)*64}]'
        # Write ownership for the next producer iteration.
        if q>1 and t=='r8':return f'[r8+r11+{row(i%8)*64}]'
        return f'[{t}+{(row(i%8)+col(1))*64}]'
    a=re.sub(r'\[(r8)\+(\d+)\]',store,a)
    a=a.replace(' add r8,524288',f' add r8,{64*row(8)}')
    print(a)
    tail=re.sub(r'\[(rdx)\+(\d+)\]',store,emit)
    print('.text\n.p2align 6\n'+tail.replace('drive_emit',base+'end'))
    b=scan[scan.index('.text'):].split('.section .note')[0].replace('spread438',base+'scan')
    b=b.replace('*8]',f'*{scale}]')
    delta=col(32)*64
    b=re.sub(r'prefetcht1 \[r10\+(\d+)\]',lambda x:f'prefetcht1 [r10+{64*col(int(x[1])//512)}]',b)
    b=b.replace('add r10,16384',f'add r10,{delta}').replace('r10-507904',f'r10-{31*delta}')
    # At the seam rdi is already the next region. Move the hint pointer
    # forward once more, skipping slab padding when crossing a slab.
    i=b.index(' lea r10,[rdi+64]')
    j=b.index('6:\n jmp 1b',i)
    seam=f' lea r10,[rdi+{q*64}]\n'
    if m>1:
        seam+=f' mov eax,ebx\n and eax,{m*4096-1}\n cmp eax,4096\n jne 6f\n'
    seam+=f' add r10,{(slab-m*q)*64}\n cmp ebx,4096\n jne 6f\n sub r10,{total*64}\n'
    b=b[:i]+seam+b[j:]
    print(b)
    defs.append(f'''extern "C" {{
    LayoutKernel {base}0,{base}0r,{base}1,{base}1r;
    decltype(drive_emit) {base}end;
    Hand {base}scan;
}}
using {name}=Layout<{m},{q},{stride},{slab},{scale},{base}0,{base}0r,{base}1,{base}1r,{base}end,{base}scan>;''')

if sys.argv[1:]==['release']:
    rotate('r3_c128_ind','rot')
    print('.section .note.GNU-stack,"",@progbits')
    sys.exit(0)

for i,label in enumerate(sys.argv[1:]):
    n='Reference' if label=='ref' else f'Plan{i}'
    if label!='ref':generate(label,n)
    cases.append(f'case {i}:return run<{n}>(c,counts,setup);')
defs.append(f'constexpr int nc={len(cases)};\nconst char* names[]={{'+','.join('"'+x+'"' for x in sys.argv[1:])+'};')
Path('variants.h').write_text('\n'.join(defs)+'\n')
Path('cases.inc').write_text('\n'.join(cases)+'\n')
print('.section .note.GNU-stack,"",@progbits')
