"""Generate physical schedules from the hand-authored, macro-expanded scan.
Only the fixed, store-disjoint scan body is supported. Keep its register map.
"""
from pathlib import Path
import re,subprocess,random,sys,collections
from train import train

def insns():
    txt=subprocess.check_output(['objdump','-d','-Mintel','--no-show-raw-insn','--disassemble=scanAsm','seed.o'],text=True)
    a=txt[txt.index('movzx'):].split('cmp ')[0]
    lines=[re.sub(r'\s+',' ',s.split(':')[-1].strip()) for s in a.splitlines()]
    return [x for x in lines if x and not x.startswith(('prefetch','add '))]

def regs(x):
    x=x.replace('eax','rax').replace('ebx','rbx').replace('r14d','r14').replace('r15d','r15').replace('xmm','zmm')
    return set(re.findall(r'\b(?:zmm\d+|rax|rbx|r14|r15)\b',x))

def decode(line):
    op,rest=line.split(' ',1)
    first,tail=rest.split(',',1)
    wr=regs(first)
    rd=regs(tail)
    if '{k1}' in first or op=='vpternlogd':rd|=wr
    if op=='vmovntdq':assert not wr
    else:assert len(wr)==1
    kind,lat={
      'vmovntdq':('S',1),'movzx':('R',4),'vmovdqa32':('L',5),
      'vmovdqa64':('L',5),'vpbroadcastd':('L',5),'vinserti32x4':('I',1),
      'vshufi32x4':('P',4),'vpshufb':('P',2),'vpxord':('X',1),
      'vpxorq':('X',1),'vpternlogd':('X',1),'vgf2p8affineqb':('G',3),
      'vgf2p8mulb':('G',3)}[op]
    return rd,wr,kind,lat

def graph(ops,physical=True):
    last={}; seen=collections.defaultdict(set); store=None
    deps=[]
    for i,(rd,wr,k,lat) in enumerate(ops):
        need={}
        for r in rd:
            if r in last:
                j=last[r]
                # Index to result includes a nominal load hit. The vector input of an insert is separate.
                need[j]=ops[j][3]+(5 if k=='I' and r[0]=='r' else 0)
        if physical:
            if k=='S':
                if store is not None:need.setdefault(store,0)
                store=i
            for r in wr:
                if r in last:need.setdefault(last[r],0)
                for j in seen[r]:need.setdefault(j,0)
        for r in rd:seen[r].add(i)
        for r in wr:last[r]=i;seen[r].clear()
        deps.append(need)
    return deps

def liveness(ops,order):
    live={f'zmm{j}' for j in [0,1,2,3,*range(22,32)]}
    counts=[]
    for i in reversed(order):
        rd,wr,k,lat=ops[i];live.difference_update(wr);live.update(rd)
        counts.append(sum(r.startswith('zmm') for r in live))
    assert len(live)==14
    return max(counts),sum(counts)/len(counts)

def schedule(ops,seed):
    rng=random.Random(seed)
    deps=graph(ops)
    height=[o[3] for o in ops]
    for i in reversed(range(len(ops))):
        for j,L in deps[i].items():height[j]=max(height[j],height[i]+max(L,1))
    done={}; order=[]
    # This priority is a dispatch heuristic, separate from the ALU lower bound.
    noise=[0,2,6,12][seed%4]
    bias=[0,.05,.2][seed//4%3]
    score=[height[i]+rng.random()*noise-bias*i for i in range(len(ops))]
    queue=sorted(range(len(ops)),key=lambda j:-score[j])
    tick=0
    while queue:
        load=store=vector=gf=shuffle=0
        for _ in range(6):
            for i in queue:
                k=ops[i][2]
                if k in 'RLI' and load==2 or k=='S' and store:continue
                if k in 'XGIP' and vector==2 or k=='G' and gf or k in 'IP' and shuffle:continue
                if any(j not in done or done[j]+d>tick for j,d in deps[i].items()):continue
                queue.remove(i);order.append(i);done[i]=tick
                load+=k in 'RLI';store+=k=='S';vector+=k in 'XGIP';gf+=k=='G';shuffle+=k in 'IP'
                break
            else:break
        tick+=1
    pos={i:j for j,i in enumerate(order)}
    assert all(pos[k]<pos[i] for i,d in enumerate(deps) for k in d)
    return order,tick

def main():
    p,s=train(0,0,0,1)
    Path("varp.S").write_text(p)
    Path("seed.S").write_text(s)
    subprocess.run(['gcc','-c','seed.S','-o','seed.o'],check=True)
    lines=insns()
    ops=list(map(decode,lines))
    assert sum(x[2]=='R' for x in ops)==64 and sum(x[2]=='S' for x in ops)==16
    print(collections.Counter(x[2] for x in ops),liveness(ops,range(len(ops))))
    times={}
    for epoch in range(65):
        start=times.get('zmm0',0)
        for rd,wr,k,L in ops:
            if not wr:continue
            when=max((times.get(t,0) for t in rd),default=0)
            for r in wr:times[r]=when+L
    print("Renamed recurrence cycles",times['zmm0']-start)
    a=s[:s.index('    route4 0, 0, 8,9,10,11')]
    b=s[s.index('    cmp rdx, r10'):]
    tail='    add r13,1024\n    add rdx,128\n    add rcx,32\n    add rsi,1024\n'
    for seed in map(int,sys.argv[1:]):
        order,ticks=schedule(ops,seed)
        peak,mean=liveness(ops,order)
        print(seed,ticks,peak,round(mean,3))
        body=''.join('    '+lines[j]+'\n' for j in order)
        Path(f's{seed}.S').write_text(a+body+tail+b)
if __name__=='__main__':main()
