"""Inspect the linked steady loop and trace every decoded address through the back edge."""
from pathlib import Path
import re,census as c
from statistics import median
fs=dict(c.parse(Path('asm.txt').read_text()).values())
names=dict(zip('eax ebx r14d r15d r8d r12d r11d ebp'.split(),'rax rbx r14 r15 r8 r12 r11 rbp'.split()))
names['r10d']='r10'
def offset(a):
    m=re.search(r'\[rdx(?:\+(0x[0-9a-f]+))?\]',a)
    return int(m[1] or '0',0)
def trace(body):
    scalar={};vec={};intervals=[];hints=[];loads=[];extract=0
    for step in range(3):
        n=128*step
        demand=[]
        for j,ins in enumerate(body):
            k=step*len(body)+j
            op,a=ins.op,ins.args
            dst,*args=a.split(',')
            if re.fullmatch('[xyz]mm[0-9]+',dst):
                vec.pop('x'+dst[1:],None)
            if op=='mov' and 'DWORD PTR [rdx' in a:
                scalar[names[dst]]=n+offset(a),k,k
            elif op=='movzx' and '[' not in a:
                src={'r8w':'r8','r12w':'r12','bp':'rbp','r11w':'r11'}[args[0]]
                idx,start,_=scalar[src]
                scalar[names[dst]]=idx,start,k
            elif op=='shr' and dst in names:
                idx,start,_=scalar[names[dst]]
                scalar[names[dst]]=idx+2,start,k
            elif op=='movzx':
                scalar[names[dst]]=n+offset(a),k,k
            elif op in ('vmovdqu16','vpmovzxwd'):
                vec[dst]=n+offset(a),k
            elif op in ('vpextrw','vpextrd'):
                if not step and args[0] not in vec:continue
                base,start=vec[args[0]]
                scalar[names[dst]]=base+2*int(args[1],0),start,k
                if step==1:extract+=1
            elif '[rdi+' in a:
                r=re.search(r'\[rdi\+(\w+)\*8\]',a)[1]
                if step:
                    ix,begin,end=scalar[r]
                    if op.startswith('prefetch'):
                        if step==1:hints.append(ix-n)
                    else:
                        demand.append(ix-n)
                        if step==1:
                            intervals.append((end,k))
                            loads.append(k-begin)
        if step:assert demand==[i//16*32+i%4*8+i%16//4*2 for i in range(64)],demand
    assert sorted(hints)==[128,130,136,138,144,146,152,154],hints
    peak=max(sum(a<=j<b for a,b in intervals) for j in range(len(body)*2))
    gaps=[b-a for a,b in intervals]
    return peak,median(gaps),median(loads),sum(gaps)/64,extract
print('id insn Zpeak Zcarry loads bytes storeB hints routed_peak gap_decode gap_read avg_decode extracts loop_bytes')
for j in range(len(Path('map.inc').read_text().splitlines())):
    fn=fs['joint'+str(j)]
    a,b=c.loops(fn)[0]
    body=fn[a:b]
    assert not any('rsp' in t.args or re.search(r'\[rbp',t.args) for t in fn)
    v=c.live(body,True)
    x=c.census(body)
    assert x['store_bytes']==1024 and x['prefetch']==26
    print(j,len(body),v['max_live'],len(v['live_in']),x['loads'],x['load_bytes'],x['store_bytes'],x['prefetch'],*trace(body),fn[b].pc-fn[a].pc)
