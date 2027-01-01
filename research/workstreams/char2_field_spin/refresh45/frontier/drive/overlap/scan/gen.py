"""Generate scan schedules for the fixed-map GF(2^16) forward encoder."""
from pathlib import Path
import contextlib,io,runpy,re,sys
from collections import Counter
with contextlib.redirect_stdout(io.StringIO()):
    cfg=runpy.run_path('emit438.py')
L=cfg['lines']
base=Path('drive.S').read_text()
print(base[:base.index('.text')])
def model(code):
    rows=code.split('\n1:\n')[1].split(' sub rbx')[0].splitlines()
    # Count architectural vector registers. Include xmm subregisters.
    live=set(range(16)) | {int(i) for i in re.findall(r'vmovdqa32 xmm(\d+)',code.split('\n1:\n')[0])}
    boundary=live.copy()
    peak=0
    hist=Counter()
    for row in reversed(rows):
        ids=[int(i) for i in re.findall(r'[xz]mm(\d+)',row)]
        if ids:
            if not row.startswith(' vmovntdq'):
                d=ids.pop(0)
                live.discard(d)
                if 'vpternlog' in row:ids.append(d)
            live.update(ids)
        assert all(0<=i<32 for i in live)
        peak=max(peak,len(live))
        hist[len(live)]+=1
    assert live==boundary,(live,boundary)
    op=Counter(x.split()[0] for x in rows if x.startswith(' ') and x.strip() and '#' not in x)
    print('peak',peak,'mean',round(sum(k*n for k,n in hist.items())/len(rows),2),'ops',sum(op.values()),dict(op),file=sys.stderr)

op,xor,mem,const,flip,load,indices,diagonal,masks=[cfg[k] for k in ('op','xor','mem','const','flip','load','indices','diagonal','masks')]
B,last=8,5
def stage(j,forward,width):
    bit=1<<(j if j<2 else j-2)
    pairs=[]
    for i in range(B):
        a=i%bit+2*(i//bit)*bit
        pairs.append((a,a+bit))
    for first in range(0,8,width):
        save=pairs[first:first+width]
        subset=list(enumerate(save,first))
        def tmp(i):return 16+i%width
        if j==last or not forward:
            for i,(a,b) in subset:xor(tmp(i) if j==last else b,a,b)
        for i,(a,b) in subset:
            if j>=2:
                c=const(j,forward,i)
                if c:op('vgf2p8affineqb',tmp(i),tmp(i) if j==last else b,f'QWORD PTR [rip+M+{8*c}]{{1to8}}','0')
            else:op('vgf2p8mulb',tmp(i),tmp(i) if j==last else b,mem('r9',(6*forward+j)*8+i))
        for i,(a,b) in subset:
            if not(j>=2 and const(j,forward,i)==0):xor(a,a,tmp(i))
            if forward:xor(b,b,tmp(i) if j==last else a)
def butterfly(width,early):
    for j in range(early,2):stage(j,False,width)
    flip()
    for j in range(2,5):stage(j,False,width)
    stage(5,True,width)
    for j in (4,3,2):stage(j,True,width)
    flip();stage(1,True,width);stage(0,True,width)

def aligned_masks():
    for offset in range(4):
        for d in (0,2):
            print('.byte',','.join(str(16*offset+4*(i//16)+d+i%2) for i in range(64)))
if any(set(label.split('_')) & {'ad','ap'} for label in sys.argv[1:]):
    print('.balign 64\nselector:')
    aligned_masks()

def d2_aligned(flags):
    for k in range(4):
        for i in range(2):op('vmovdqa64',18+i,mem('rip+selector',2*k+i))
        for j in range(4):
            a=4*j+k
            p=mem('rdx',4+j)
            op('vpermb',16,19,p)
            op('vpshufb',17,a,'[rip+masks+128]')
            op('vgf2p8mulb',17,17,16)
            op('vpermb',16,18,p)
            op('vgf2p8mulb',a,a,16)
            xor(a,a,17)

def d2_small(begin=0,end=16):
    for i in range(2):op('vmovdqa64',18+i,mem('rip+masks',i))
    for a in range(begin,end):
        pos=256+a*16
        p=f'[rdx+{pos}]'
        if pos<=448:op('vpermb',16,19,p)
        else:
            op('vbroadcasti32x4',16,'XMMWORD PTR '+p)
            op('vpshufb',16,16,19)
        op('vpshufb',17,a,'[rip+masks+128]')
        op('vgf2p8mulb',17,17,16)
        if pos<=448:op('vpermb',16,18,p)
        else:
            op('vbroadcasti32x4',16,'XMMWORD PTR '+p)
            op('vpshufb',16,16,18)
        op('vgf2p8mulb',a,a,16)
        xor(a,a,17)

def local_pre(b,x):
    a=2*b
    xor(16,a,a+1);xor(17,x+2,x+3)
    for k in (16,17):op('vgf2p8affineqb',k,k,'QWORD PTR [rip+M+16]{1to8}','0')
    xor(18,a,16);xor(19,a+1,16)
    xor(x,x,a);xor(x+1,x+1,a+1)
    xor(a,x,17);xor(a+1,x+1,17)
    xor(a,a,x+2);xor(a+1,a+1,x+3)
    xor(x+2,x+2,18);xor(x+3,x+3,19)
    cfg['transpose'](list(range(x,x+4)),list(range(16,20)))
    for i in range(4):op('vmovntdq',mem('rsi',4*b+i),x+i)

def opt(flags,key,d):
    return next((int(v[len(key):]) for v in flags if re.fullmatch(key+'[0-9]+',v)),d)
def blend(rows,work,start,step):
    for i,part in reversed(list(enumerate(work))):
        pos=min(len(rows),start+step*i)
        rows[pos:pos]=part
def level(j,b):
    if j==0:indices=[b]
    else:indices=[b-1,b] if b&1 else []
    for i in indices:
        a=(i//2)*4+(i%2) if j else 2*i
        k=a+(1<<j)
        xor(k,k,a)
    for i in indices:
        a=(i//2)*4+(i%2) if j else 2*i
        op('vgf2p8mulb',16+(i%2),a+(1<<j),mem('r9',j*8+i))
    for i in indices:
        a=(i//2)*4+(i%2) if j else 2*i
        xor(a,a,16+(i%2))
def schedule(flags):
    blocks=opt(flags,'b',2)
    width=opt(flags,'w',4 if blocks==3 else 8)
    gap=opt(flags,'g',34 if blocks==3 else 54)
    first=32-4*blocks
    base_rows=L(cfg['scan'])
    print(*base_rows[:base_rows.index('.p2align 6',5)+1],sep='\n')
    for b in range(blocks):
        for i in range(4):
            indices(b,i,'rcx');load(first+4*b,i)
    print('1:')
    for i in range(4):print(f' prefetcht0 [rcx+{opt(flags,"r",1)*256+i*64}]')
    for i in range(8):print(f' prefetcht0 [rdx+{opt(flags,"k",2)*512+i*64}]')
    delay=opt(flags,'d',blocks)
    if 'pair' in flags:roll2(flags,blocks,delay)
    elif 'roll' in flags:
        assert blocks==2
        # Two alternating slots in 20:23 and 24:27. Consume the two
        # preloads and start the third one underneath the second block.
        def slot(b):return 28 if b==1 else (24 if b%2==0 else 20)
        masks_ready=False
        for b in range(8):
            rows=L(local_tern if 'tern' in flags else local_pre,b,slot(b))
            if b==1:rows+=L(masks);masks_ready=True
            if b>=delay:
                assert masks_ready
                dz=L(diagonal,b-delay)
                # Map diagonal temporaries to 16:19,31 and a free register
                # from the data we just emitted.
                dz=[re.sub(r'zmm(20|21)\b',lambda m:'zmm'+str(slot(b)+int(m[1])-20 if b>1 else 31 if m[1]=='20' else 21),x) for x in dz]
                rows+=dz
            if b>=1 and b<7:
                work=[L(indices,b+1,i,'rcx')+L(load,slot(b+1),i) for i in range(4)]
                blend(rows,work,opt(flags,'u',0),opt(flags,'v',8))
            print(*rows,sep='\n')
    else:
        for b in range(blocks):local_pre(b,first+4*b)
        masks()
        for b in range(blocks,8):
            cfg['local'](b)
            if b>=delay:diagonal(b-delay)
    pre=[]
    early=opt(flags,'e',0)
    for b in range(8-delay,8):
        pre+=L(diagonal,b)
        for j in range(early):pre+=L(level,j,b)
    old=L(cfg['refresh'])
    pre+=old[old.index(' lea r13,[rcx+256]'):old.index('5:')+1]
    rows=L(butterfly,width,early)
    tail=opt(flags,'t',0)
    if tail:
        # Once back in packet layout the last two levels are
        # independent across quartets. Finish ready quartets first.
        assert width==4 and tail in (1,2,3,4)
        suffix=L(stage,1,True,4)+L(stage,0,True,4)
        assert rows[-len(suffix):]==suffix
        rows=rows[:-len(suffix)]
        for g in range(0,16,8 if tail in (2,4) else 4):
            m=8 if tail in (2,4) else 4
            if tail in (3,4):
                fliprows=L(flip)
                if g==0:rows=rows[:-len(fliprows)]
                rows+=fliprows[2*g:2*(g+m)]
            for j in [1,0]:
                stride=1<<j
                pairs=[(i,i+stride) for i in range(g,g+m) if not i&stride]
                for i,(a,b) in enumerate(pairs):
                    op_rows=L(op,'vgf2p8mulb',16+i,b,mem('r9',48+8*j+g//2+i))
                    rows+=op_rows
                for i,(a,b) in enumerate(pairs):rows+=L(xor,a,a,16+i)+L(xor,b,b,a)
            rows+=L(d2_small,g,g+m)
    elif 'ad' in flags:rows+=L(d2_aligned,flags)
    elif blocks==3 or 'small' in flags:rows+=L(d2_broadcast if 'bd' in flags else d2_small)
    else:
        for i in range(2):rows.append(f' vmovdqa64 zmm{22+i}, [rip+masks+{i*64}]')
        for b in range(8):rows+=L(diagonal,b,True)
    work=[]
    for i in range(4):
        for b in range(blocks):
            work.append(L(indices,b,i,'r13')+L(load,first+4*b,i))
    ordering=opt(flags,'o',0)
    if ordering==1:work=[work[i*blocks+b] for b in range(blocks) for i in range(4)]
    elif ordering==2:work=[work[i*blocks+b] for j in (0,2) for b in range(blocks) for i in (j,j+1)]
    elif ordering==3:work=[work[i] for i in (0,1,3,4,2,6,5,7,9,8,10,11)]
    elif ordering==4:work=[work[i] for i in (0,1,3,4,6,7,9,10,2,5,8,11)]
    elif ordering==5:work=[work[i] for i in (0,3,1,6,4,2,9,7,5,10,8,11)]
    lead=opt(flags,'l',0)
    assert (len(work)-1)*gap+lead<=len(rows)
    blend(rows,work,lead,gap)
    rows=pre+rows
    blend(rows,[[f' prefetcht1 [r10+{i*512}]'] for i in range(32)],opt(flags,'p',170),opt(flags,'s',10))
    print(*rows,sep='\n')
    print(*base_rows[base_rows.index(' add r10,16384'):],sep='\n')

def aligned_pair(b,m):
    for k in range(2):
        for i in range(2):op('vmovdqa64',m+i,mem('rip+selector',4*(b%2)+2*k+i))
        op('vpermb',16+k,m+1,mem('rdx',b//2))
        op('vpermb',18+k,m,mem('rdx',b//2))
    finish_pair(b,m)

def pair_diag(b,m):
    # Four registers in a freshly retired X slot and four temps.
    # Reload selectors into the slot that just finished streaming.
    for i in range(2):op('vmovdqa64',m+i,mem('rip+masks',i))
    for k in range(2):
        p=f'[rdx+{32*b+16*k}]'
        op('vpermb',16+k,m+1,p);op('vpermb',18+k,m,p)
    finish_pair(b,m)

def finish_pair(b,m):
    for k in range(2):op('vpshufb',m+2+k,2*b+k,'[rip+masks+128]')
    for k in range(2):
        op('vgf2p8mulb',m+2+k,m+2+k,16+k)
        op('vgf2p8mulb',2*b+k,2*b+k,18+k)
    for k in range(2):xor(2*b+k,2*b+k,m+2+k)

def roll2(flags,blocks,delay):
    # While emitting b, slot b-1 is free for the gather of b+2.
    # D1 for b-1 then borrows slot b after the last output store.
    def slot(i):return [24,28,20][i%3] if blocks==2 else 20+(i%3)*4
    for b in range(8):
        rows=L(local_tern if 'tern' in flags else local_pre,b,slot(b))
        if b>=delay:rows+=L(aligned_pair if 'ap' in flags else broad if 'br' in flags else pair_diag,b-delay,slot(b))
        if b>=delay:
            for j in range(opt(flags,'e',0)):rows+=L(level,j,b-delay)
        if b+2>=blocks and b<6:
            target=b+2
            work=[L(indices,target,i,'rcx')+L(load,slot(target),i) for i in range(4)]
            blend(rows,work,opt(flags,'u',0),opt(flags,'v',7))
        print(*rows,sep='\n')
    masks()

def broad(b,m):
    for k in range(2):
        op('vbroadcasti32x4',16+k,f'XMMWORD PTR [rdx+{32*b+16*k}]')
    for k in range(2):
        op('vpshufb',18+k,16+k,'[rip+masks+64]')
        op('vpshufb',16+k,16+k,'[rip+masks+0]')
        op('vpshufb',m+k,2*b+k,'[rip+masks+128]')
    for k in range(2):
        op('vgf2p8mulb',m+k,m+k,18+k);op('vgf2p8mulb',2*b+k,2*b+k,16+k)
    for k in range(2):xor(2*b+k,2*b+k,m+k)

def d2_broadcast():
    for a in range(16):
        off=256+a*16
        op('vbroadcasti32x4',16,f'XMMWORD PTR [rdx+{off}]')
        op('vpshufb',17,16,'[rip+masks+64]')
        op('vpshufb',18,16,'[rip+masks+0]')
        op('vpshufb',19,a,'[rip+masks+128]')
        op('vgf2p8mulb',19,19,17)
        op('vgf2p8mulb',a,a,18)
        xor(a,a,19)

def local_tern(b,x):
    a=2*b
    xor(16,a,a+1);xor(17,x+2,x+3)
    for k in (16,17):op('vgf2p8affineqb',k,k,'QWORD PTR [rip+M+16]{1to8}','0')
    for i in (0,1):xor(x+i,x+i,a+i)
    for i in (0,1):op('vpternlogd',a+i,x+2+i,16,'0x96')
    for i in (0,1):op('vpternlogd',x+2+i,x+i,17,'0x96')
    for i in range(4):
        z=a if i>=2 else x
        op('vshufi32x4',16+i,z,z+1,['0x44','0xee'][i%2])
    for i in (0,1):op('vmovdqa64',a+i,x+2+i)
    for i in range(4):op('vshufi32x4',x+i,16+i//2,18+i//2,['0x88','0xdd'][i%2])
    for i in range(4):op('vmovntdq',mem('rsi',4*b+i),x+i)

def generate(name,flags):
    code='\n'.join((L(cfg['scan']) if flags==['ref'] else L(schedule,flags))).replace('drive_scan',name)
    if 'hotx' in flags:
        code=re.sub(r'\[rdi\+\w+\*8\]','[rdi]',code)
    if 'hotd' in flags:code=code.replace(' add rdx,512','')
    if 'hotr' in flags:code=code.replace(' add rcx,256','')
    if 'nop' in flags:code=re.sub(' prefetcht. .*','',code)
    if 'noout' in flags:code=re.sub(' vmovntdq .*','',code)
    if 'tri' in flags:
        for i in range(0,16,2):
            x=20+4*((i//2)%3)
            old=''.join(f' vpxord zmm{i+j}, zmm{x+j}, zmm17\n' for j in range(2))+''.join(f' vpxord zmm{i+j}, zmm{i+j}, zmm{x+2+j}\n' for j in range(2))
            new=''.join(f' vmovdqa64 zmm{i+j}, zmm17\n vpternlogd zmm{i+j}, zmm{x+j}, zmm{x+2+j}, 0x96\n' for j in range(2))
            code=code.replace(old,new)
    # Shift route decode earlier without adding another index bank.
    dist=opt(flags,'ahead',0)
    if dist:
        r=code.splitlines()
        groups=[i for i,l in enumerate(r) if l.startswith(' movzx eax,')]
        for idx,i in reversed(list(enumerate(groups))):
            if idx and i>groups[idx-1]+8 and not any(x.startswith(('1:', '5:', ' lea',' cmp')) for x in r[groups[idx-1]+8:i]):
                pos=max(i-dist,groups[idx-1]+8)
                chunk=r[i:i+4]
                del r[i:i+4]
                r[pos:pos]=chunk
        code='\n'.join(r)
    pad=opt(flags,'pad',0)
    if pad:
        code=code.replace('\n1:\n',f'\n.fill {pad},1,0x90\n1:\n')
    return code

if sys.argv[1:]==['release']:
    # Three rolling input slots. Advance two inverse levels as soon
    # as the previous pair and its neighbor finish D1.
    flags='pair_b3_d1_v4_r3_p130_s11_e2_g24_o4_tern_l56_t2_u0_ahead1'.split('_')
    code=generate('stream438',flags)
    model(generate('drive_scan',['ref']))
    model(code)
    print(code)
    print('.section .note.GNU-stack,"",@progbits')
    sys.exit(0)

labels=sys.argv[1:]
defs=['#pragma once']
cases=[]
diagnostic=[]
for i,lab in enumerate(labels):
    flags=lab.split('_')
    name='drive_scan' if lab=='ref' else 'scan_'+str(i)
    code=generate(name,flags)
    print(lab,end=' ',file=sys.stderr)
    model(code)
    if lab!='ref':
        print(code)
        defs.append(f'extern "C" Hand {name};')
    diagnostic.append(str(int(bool(set(flags)&{'hotx','hotd','hotr','noout'}))))
    cases.append(f'case {i}:return encode<{name},pmc>(c,acc);')
defs.append(f'constexpr int nc={len(labels)};\nconst char* names[]={{'+','.join('"'+x+'"' for x in labels)+'};')
defs.append('constexpr bool diagnostic[]={'+','.join(diagnostic)+'};')
Path('variants.h').write_text('\n'.join(defs)+'\n')
Path('cases.inc').write_text('\n'.join(cases)+'\n')
print('.section .note.GNU-stack,"",@progbits')
