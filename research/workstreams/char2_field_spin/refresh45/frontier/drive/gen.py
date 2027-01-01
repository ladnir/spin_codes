"""Build specialized Peach kernels using the frozen 512x128 implementation as a base."""
import sys,io,re,contextlib,runpy
from pathlib import Path
cases=sys.argv[1:]
sys.argv=['emit16.py','512','128']
with contextlib.redirect_stdout(io.StringIO()):
    base=runpy.run_path('emit16.py')
asm=Path('base.S').read_text()
def body(name):
    return asm[asm.index('.text\n.p2align 6\n.global '+name+'\n'):].split('.size '+name+', .-'+name)[0]+'.size '+name+', .-'+name+'\n'
print(asm[:asm.index('.text')])
defs=['extern "C" {']
types=[]
sw=[]
written={}
def kernel(name,code):
    if code in written:return written[code]
    fresh='alt_'+name+'_'+str(len(written))
    decl='Hand' if name.startswith('carry') else 'decltype('+name+')'
    defs.append(f'{decl} {fresh};')
    print(code.replace(name,fresh))
    written[code]=fresh
    return fresh
print('extra:')
for mask in ([16*(i//16)//4+(i&1) for i in range(64)],
             [4*(i//16)+2+(i&1) for i in range(64)],
             [2*(i//16) for i in range(64)],
             [2*(i//16)+1 for i in range(64)],
             [128 if not i%2 else 2*(i//16)+1 for i in range(64)],
             [32 if not i%2 else 1 for i in range(64)]):
    print('.byte',','.join(map(str,mask)))
def keys(code,ptr,method):
    if method=='base':return code
    compact=method=='small'
    if compact:
        code=code.replace('add '+ptr+',128','add '+ptr+',64') if ptr=='rsi' else code.replace('add rdx,512','add rdx,256')
        code=code.replace(' mov eax,32' if ptr=='rsi' else ' push rbx',' vmovdqa64 zmm26, [rip+extra+256]\n vmovdqa64 zmm25, [rip+extra+320]\n'+(' mov eax,32' if ptr=='rsi' else ' push rbx'))
        code=code.replace('rip+masks+0','rip+extra+128').replace('rip+masks+64','rip+extra+192')
    def fix(m):
        r=int(m[1]);disp=int(m[2])
        if compact:return f'vpbroadcastq zmm{r}, QWORD PTR [{ptr}+{disp//2}]'
        if method=='perm':return f'vpermb zmm{r+2}, zmm29, [{ptr}+{disp}]\n vpermb zmm{r}, zmm28, [{ptr}+{disp}]'
        return m[0]
    code=re.sub(r'vbroadcasti32x4 zmm(1[67]), XMMWORD PTR \['+ptr+r'\+(\d+)\]',fix,code)
    for i in (16,17):
        old=f'vpshufb zmm{i+2}, zmm{i}, zmm29\n vpshufb zmm{i}, zmm{i}, zmm28'
        if method=='perm':code=code.replace(old,'')
        if compact:
            code=code.replace(old,f'vpshufb zmm{i+6}, zmm{i}, zmm26\n '+old+f'\n vgf2p8mulb zmm{i+2}, zmm{i+2}, zmm25\n vpxord zmm{i}, zmm{i}, zmm{i+6}')
    return code
def rewrite_top(shift,style):
    # Evaluate the first layer directly from the input. One virtual
    # vector occupies slot 31 of the destination between layers.
    rows=[]
    name='fft'+str(shift)
    prefix,suffix=body(name).split('1:\n',1)
    suffix=suffix[suffix.index(' add rdi,'):]
    def m(i):return f'[rsi+{i*64}]'
    def x(i):return f'[rdi+{i*64}]'
    def r(i):return f'zmm{i}'
    def mul(d,b,c):
        if 'mul' in style:rows.append(f' vgf2p8mulb {d}, {b}, [rip+products+{c*64}]')
        else:rows.append(f' vgf2p8affineqb {d}, {b}, QWORD PTR [rip+M+{8*c}]{{1to8}}, 0')
    def load(d,src):rows.append(f' vmovdqa64 {d}, {src}')
    def xor(d,a,b):rows.append(f' vpxord {d}, {a}, {b}')
    def block(start,j):
        gap=1<<(j-2)
        free='free' in style and start>=16
        tmp=r(15 if free else 31)
        if free and j==5:load(r(31),m(31))
        c=base['tw'](j,shift+4*start)
        for k in range(gap):
            a=start+k
            b=a+gap
            if j==6:
                if not c:
                    load(r(a),x(a))
                    xor(r(b),r(a),x(b))
                else:
                    load(r(b),x(b))
                    mul(r(a),r(b),c)
                    xor(r(a),r(a),x(a))
                    xor(r(b),r(a),r(b))
                if b==31:load(m(31),r(31))
            elif b==31 and not free:
                if c:
                    load(r(b),m(b))
                    mul(r(b),r(b),c)
                    xor(r(a),r(a),r(b))
                xor(r(b),r(a),m(b))
            else:
                if c:
                    mul(tmp,r(b),c)
                    xor(r(a),r(a),tmp)
                xor(r(b),r(b),r(a))
            if j==2 and 'late' not in style:
                load(m(a),r(a));load(m(b),r(b))
            elif j!=6 and b==31 and not free:load(m(b),r(b))
        if 'tree' in style and j>2:
            block(start,j-1)
            block(start+gap,j-1)
    if 'free' in style:assert 'tree' in style and 'late' not in style
    if 'tree' in style:block(0,6)
    else:
        for j in range(6,1,-1):
            for k in range(0,32,1<<(j-1)):block(k,j)
    if 'late' in style:
        for i in range(31):load(m(i),r(i))
    return prefix+'1:\n'+'\n'.join(rows)+'\n'+suffix

print('products:')
for c in range(256):print(f'.fill 64,1,{c}')
print('permutes:')
for q in range(4):
    for side in range(2):
        print('.byte',','.join(str(q*16+4*(i//16)+2*side+i%2) for i in range(64)))
def alignkeys(code,ptr,n):
    where=' mov eax,32' if ptr=='rsi' else ' push rbx'
    code=code.replace(' vmovdqa64 zmm28, [rip+masks+0]\n vmovdqa64 zmm29, [rip+masks+64]\n','')
    if n==4 and ptr=='rdx':
        code=code.replace(' vmovdqa64 zmm30, [rip+masks+128]\n','').replace(', zmm30\n',', [rip+masks+128]\n')
    first=8 if ptr=='rsi' else 24
    code=code.replace(where,''.join(f' vmovdqa64 zmm{first+i}, [rip+permutes+{i*64}]\n' for i in range(2*n))+where)
    def fix(m):
        d=int(m[3])
        off=d%(n*16)
        return f'vpermb zmm{m[1]}, zmm{first+off//8+int(m[2])-28}, [{ptr}+{d-off}]'
    return re.sub(r'vpermb zmm(1[6789]), zmm(2[89]), \['+ptr+r'\+(\d+)\]',fix,code)
print('cross: .fill 32,2,288')
def roots(code,which):
    # The roots of y^2+y=x have the same high coefficient b, with
    # b^2+b=0. The trace of x depends only on bits 5 and 7.
    prefix,rest=code.split('1:\n',1)
    loop,end=rest.split(' dec eax\n',1)
    high=loop
    for i in range(4):
        high=high.replace(f' vpbroadcastw zmm27, WORD PTR [r8+{26+4*i}]\n','')
    start=loop.index(' vpshufb zmm16, zmm4, zmm30')
    stop=loop.index(' vpxord zmm7, zmm3, zmm7\n',start)+len(' vpxord zmm7, zmm3, zmm7\n')
    low=loop[:start]
    for i in range(4):
        low+=f' vpbroadcastw zmm{20+i}, WORD PTR [r8+{24+4*i}]\n vgf2p8mulb zmm{20+i}, zmm{20+i}, zmm{4+i}\n'
    for i in range(4):
        low+=f' vpxord zmm{i}, zmm{i}, zmm{20+i}\n vpxord zmm{4+i}, zmm{i}, zmm{4+i}\n'
    low+=loop[stop:]
    pref=prefix.split(' mov eax,32')[0]+' vmovdqa64 zmm27, [rip+cross]\n'
    if which=='root':
        return pref+' mov eax,32\n.p2align 6\n1:\n test BYTE PTR [r8+27],1\n jnz 2f\n'+low+' jmp 3f\n.p2align 6\n2:\n'+high+'3:\n dec eax\n'+end
    return pref+' mov r9d,4\n4:\n mov eax,8\n test BYTE PTR [r8+27],1\n jnz 2f\n.p2align 6\n1:\n'+low+' dec eax\n jnz 1b\n jmp 3f\n.p2align 6\n2:\n'+high+' dec eax\n jnz 2b\n3:\n dec r9d\n jnz 4b\n'+end.split(' jnz 1b\n')[1]
def pipeline(code,opt):
    # Move D1 away from the stream of stores. All six additional
    # temporaries are dead during the four gather chains.
    lines=code.splitlines()
    def rename(row,regs):
        return re.sub(r'([xz]mm)(\d+)',lambda m:m[1]+str(regs.get(int(m[2]),int(m[2]))),row)
    if opt.startswith('mix'):
        delay=int(opt[3:])
        idx=lines.index(' add r10,16384')
        sections=[lines.index(f' prefetcht1 [r10+{2048*i}]') for i in range(8)]+[idx]
        for b in reversed(range(2,8)):
            lo,hi=sections[b:b+2]
            sel=next(i for i in range(lo,hi) if lines[i].startswith(' vpermb'))
            part=[rename(v,dict(zip(range(16,22),(24,25,26,27,21,31)))) for v in lines[sel:hi]]
            del lines[sel:hi]
            at=[i for i in range(lo,sel) if lines[i].startswith(' prefetcht1') or lines[i].startswith(' vpxord zmm21,')][delay]
            lines[at:at]=part
    if opt.startswith('pair'):
        # Carry eight gather chains across H in 24..31. Move the two
        # D2 selectors down into the first available registers after H.
        pre=[]
        for b in (1,0):
            start=lines.index(f' prefetcht1 [r10+{b*2048}]')
            hi=lines.index(' vpxord zmm21, zmm18, zmm19',start)
            gather=[v for v in lines[start:hi] if '[rdi+' in v or 'movzx' in v]
            assert len(gather)==32
            lines[start:hi]=[v for v in lines[start:hi] if v not in gather]
            regs={i:8+i+4*b for i in range(16,20)}
            pre.insert(0,[rename(v,regs) for v in gather])
            replace=lines.index(' vshufi32x4 zmm16, zmm20, zmm22, 0x88',start)
            for i in range(start,replace):lines[i]=rename(lines[i],regs)
        controls=[v for v in lines if 'rip+masks' in v]
        assert len(controls)==3
        pos=lines.index(' prefetcht1 [r10+4096]')
        lines[pos:pos]=controls
        prologue=lines.index('1:')
        lines[prologue:prologue]=pre[0]+pre[1]
        mid=lines.index(' vpxord zmm1, zmm0, zmm1',lines.index(' add r10,16384'))
        d2=lines.index(' vpermb zmm18, zmm29, [rdx+256]')
        end=lines.index(' add rsi,2048')
        assert not any(re.search(r'zmm(2[4-9]|3[01])',v) for v in lines[mid:d2])
        for i in range(d2,end):
            lines[i]=rename(lines[i],{28:22,29:23}).replace(', zmm30',', [rip+masks+128]')
        lines[d2:d2]=[rename(v,{28:22,29:23}) for v in controls[:2]]
        span=int(opt[4:])
        for i in reversed(range(8)):
            pos=mid+span*i
            assert pos<end
            half=i%2
            offset=(i//2)*8
            lines[pos:pos]=[v.replace('rcx+','r13+') for v in pre[half][offset:offset+8]]
        lines[mid:mid]=[' lea r13,[rcx+256]',' cmp rbx,128',' cmove r13,rcx']
        lines.insert(lines.index(' mov rbx,r8')+1,' push r13')
        lines.insert(lines.index(' pop r12'),' pop r13')
    if opt.startswith('lead'):
        # Move the first four X chains of the next packet into H.
        # Peel the last iteration using a conditional choice of a valid route slice.
        start=lines.index('1:')
        hi=lines.index(' vpxord zmm21, zmm18, zmm19')
        gather=[v for v in lines[start+1:hi] if '[rdi+' in v or 'movzx' in v]
        assert len(gather)==32
        lines[start+1:hi]=[v for v in lines[start+1:hi] if v not in gather]
        prefix=[rename(v,{16:24,17:25,18:26,19:27}) for v in gather]
        lines[start:start]=prefix
        replace=lines.index(' vshufi32x4 zmm16, zmm20, zmm22, 0x88')
        for i in range(start+len(prefix)+1,replace):
            lines[i]=rename(lines[i],{16:24,17:25,18:26,19:27})
        middle=lines.index(' add r10,16384')+1
        end=lines.index(' add rsi,2048')
        assert not any(re.search(r'zmm2[4-7]',v) for v in lines[middle:end])
        span=int(opt[4:])
        for i in reversed(range(4)):
            pos=middle+span*i
            assert pos<end
            lines[pos:pos]=[v.replace('rcx+','r13+') for v in prefix[8*i:8*i+8]]
        lines[middle:middle]=[' lea r13,[rcx+256]',' cmp rbx,128',' cmove r13,rcx']
        lines.insert(lines.index(' mov rbx,r8')+1,' push r13')
        lines.insert(lines.index(' pop r12'),' pop r13')
    return '\n'.join(lines)+'\n'

def change(opts):
    tile,ahead,early,ca,cd=8,1,3,0,0
    for key in opts:
        if re.fullmatch('t[0-9]+',key):tile=int(key[1:])
        if re.fullmatch('a[0-9]+',key):ahead=int(key[1:])
        if re.fullmatch('e[0-9]+',key):early=int(key[1:])
    f0,f1=body('fft0'),body('fft128')
    emit=body('emit8')
    scan=body('carry'+str(early))
    if tile!=8:
        for i in range(8):
            pos=(i//tile*tile*4096+(i%tile)*4)*16
            emit=emit.replace(f'[rdx+{64*i}]',f'[rdx+{pos}]')
    def hints(m):
        i=int(m[1])//512
        if 'np' in opts:return ''
        kind='t0' if 'l1' in opts else 't1'
        return f'prefetch{kind} [r10+{i*tile*64}]'
    scan=re.sub(r'prefetcht1 \[r10\+(\d+)\]',hints,scan).replace('add r10,16384',f'add r10,{tile*2048}')
    if 'nt' in opts:emit=emit.replace('vmovdqa64 [rdx','vmovntdq [rdx')
    for method,tag in [('small','s'),('perm','p')]:
        if tag+'o' in opts:
            emit=keys(emit,'rsi',method)
            ca=int(method=='small')
        if tag+'i' in opts:
            scan=keys(scan,'rdx',method)
            cd=int(method=='small')
    for key in opts:
        if key.startswith('w'):
            mode='prefetcht0' if 'read' in opts else 'prefetchw'
            pf=[f' {mode} [rdx+{512*int(key[1:])+i*64}]' for i in range(8)]
            emit=emit.replace('1:\n','1:\n'+'\n'.join(pf)+'\n')
        if key.startswith('k'):
            pf=int(key[1:])*512
            scan=scan.replace('1:\n','1:\n'+''.join(f' prefetcht0 [rdx+{pf+64*i}]\n' for i in range(8)))
        if re.fullmatch('b[0-9]+',key):
            pf=int(key[1:])*128
            emit=emit.replace('1:\n',f'1:\n prefetcht0 [rsi+{pf}]\n prefetcht0 [rsi+{pf+64}]\n')
    if 'fft' in opts:
        f0,f1=[rewrite_top(i,opts) for i in (0,128)]
    if 'tri' in opts:
        for i in range(0,16,2):
            old=''.join(f' vpxord zmm{j+i}, zmm{j+16}, zmm21\n' for j in range(2))+''.join(f' vpxord zmm{j+i}, zmm{j+i}, zmm{j+18}\n' for j in range(2))
            new=''.join(f' vmovdqa64 zmm{j+i}, zmm21\n vpternlogd zmm{j+i}, zmm{j+16}, zmm{j+18}, 0x96\n' for j in range(2))
            assert old in scan
            scan=scan.replace(old,new)
    if 'bundle' in opts:
        for k in (0,8,16):
            before=f'QWORD PTR [r8+{k}]{{1to8}}'
            first=emit.rfind('\n',0,emit.index(before))
            emit=emit[:first]+f'\n vpbroadcastq zmm{24+k//8}, QWORD PTR [r8+{k}]'+emit[first:].replace(before,f'zmm{24+k//8}')
    for key in opts:
        if key.startswith('in'):
            # Demand input prefetches across each 2 KiB chunk.
            lead=int(key[2:])*1024 if 'half' in opts else int(key[2:])*2048
            step=2 if 'thin' in opts else 1
            hint='prefetcht1' if 'l2' in opts else 'prefetcht0'
            def pf(c):
                rows=c.splitlines()
                ins=[j for j,row in enumerate(rows) if row.startswith(' vpxord')]
                for i in reversed(range(0,32,step)):
                    rows.insert(ins[i*len(ins)//32],f' {hint} [rdi+{lead+i*64}]')
                return '\n'.join(rows)+'\n'
            f0,f1=pf(f0),pf(f1)
        if key.startswith('u'):
            scan=alignkeys(scan,'rdx',int(key[1:]))
        if key.startswith('v'):
            emit=alignkeys(emit,'rsi',int(key[1:]))
    for key in opts:
        if key.startswith(('mix','lead','pair')):scan=pipeline(scan,key)
    if 'dist' in opts or 'back' in opts:
        pieces=scan.splitlines()
        hints=[x for x in pieces if 'prefetcht1 [r10' in x]
        rows=[x for x in pieces if x not in hints]
        start=rows.index('1:')+1
        end=rows.index(' add r10,16384')
        rows.pop(end)
        if 'back' in opts:start=end
        end=rows.index(' add rsi,2048')
        rows.insert(end,' add r10,16384')
        slot=next((int(v[1:]) for v in opts if v.startswith('q')),0)
        if slot==0:
            for j in reversed(range(32)):rows.insert(start+(end-start)*j//32,hints[j])
        else:
            first=start+slot//100
            stride=slot%100
            assert first+31*stride<end
            for j in reversed(range(32)):
                i=first+j*stride
                while rows[i].startswith(' vpermb'):i-=1
                rows.insert(i,hints[j])
        scan='\n'.join(rows)+'\n'
    for key in opts:
        if re.fullmatch('r[0-9]+',key):
            pf=int(key[1:])*256
            scan=scan.replace('1:\n','1:\n'+''.join(f' prefetcht0 [rcx+{pf+64*i}]\n' for i in range(4)))
    for key in opts:
        if key in ('root','oct'):emit=roots(emit,key)
    if 'po' in opts and 'safe' in opts:
        def safe_end(m):
            if int(m[3])<=64:return m[0]
            return f'vbroadcasti32x4 zmm{m[4]}, XMMWORD PTR [rsi+{m[3]}]\n vpshufb zmm{m[1]}, zmm{m[4]}, zmm{m[2]}\n vpshufb zmm{m[4]}, zmm{m[4]}, zmm{m[5]}'
        emit=re.sub(r'vpermb zmm(1[89]), zmm(\d+), \[rsi\+(\d+)\]\n vpermb zmm(1[67]), zmm(\d+), \[rsi\+\3\]',safe_end,emit)
        assert not re.search(r'vpermb .*\[rsi\+(80|96|112)\]',emit)
    if 'safe' in opts or 'latekeys' in opts:
        limit=448 if 'safe' in opts else 240
        def loadpair(m):
            offset=int(m[3])
            if offset<=limit:return m[0]
            tmp=m[4]
            return f'vbroadcasti32x4 zmm{tmp}, XMMWORD PTR [rdx+{offset}]\n vpshufb zmm{m[1]}, zmm{tmp}, zmm{m[2]}\n vpshufb zmm{tmp}, zmm{tmp}, zmm{m[5]}'
        scan=re.sub(r'vpermb zmm(1[89]), zmm(\d+), \[rdx\+(\d+)\]\n vpermb zmm(1[67]), zmm(\d+), \[rdx\+\3\]',loadpair,scan)
        assert not re.search(r'vpermb .*\[rdx\+(464|480|496)\]',scan)
    for key in opts:
        if key.startswith('j'):
            count=int(key[1:])
            assert count in (2,4,8,256) and tile==8 and ahead==1
            scan=scan.replace(' mov rbx,r8',f' mov ebx,{4096*count}')
            # In a tile, carry flows to the next 64-byte line every
            # 4096 records. Last packet of each call discards lookahead.
            scan=scan.replace(' cmove r13,rcx',' cmove r13,rcx\n je 5f\n mov eax,ebx\n and eax,4095\n cmp eax,128\n jne 5f\n lea rdi,[r10-507904]\n5:')
            step=' lea r10,[rdi+64]'
            if count==256:
                # rdi was updated to the new region base. After entering
                # region 7,15,... prefetch the next tile. At 255 wrap.
                step+='\n mov eax,ebx\n and eax,32767\n cmp eax,4096\n jne 6f\n add r10,523776\n cmp ebx,4096\n jne 6f\n sub r10,16777216\n6:'
            scan=scan.replace(' sub rbx,128\n jnz 1b',' sub rbx,128\n jz 7f\n test ebx,4095\n jnz 1b\n'+step+'\n jmp 1b\n7:')
    # EXPERIMENTS
    return tile,ahead,ca,cd,kernel('fft0',f0),kernel('fft128',f1),kernel('emit8',emit),kernel('carry'+str(early),scan)
for i,case in enumerate(cases):
    t,a,x,y,f,g,h,s=change(case.split('_'))
    pad=next((int(k[1:])*4 for k in case.split('_') if k.startswith('z')),0)
    assert pad<=2048
    span=next((int(k[1:]) for k in case.split('_') if k.startswith('j')),1)
    types.append(f'struct C{i}{{static constexpr int span={span},tile={t},pad={pad},ahead={a},ca={x},cd={y};static constexpr auto fft0={f},fft1={g},emit={h},scan={s};}};')
    sw.append(f'case {i}:return apply<C{i},perf>(c,acc);')
print('.section .note.GNU-stack,"",@progbits')
Path('cases.inc').write_text('\n'.join(defs+['}']+types)+f'\nconstexpr int nc={len(cases)};\nconst char* names[]={{'+','.join('"'+x+'"' for x in cases)+'};\n')
Path('switch.inc').write_text('\n'.join(sw)+'\n')
