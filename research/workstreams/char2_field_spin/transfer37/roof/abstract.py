"""Bound immediate ALU issue of the scan DAG, including carried state.
Resources are an optimistic model. Ignore addresses, load and store latency,
and physical register names. Bound the live SSA results including state.
"""
from schedule import decode,insns,graph
from collections import Counter
from math import ceil

def trial(raw,cap,epochs=40,bias=0):
    # Prelude/epilogue excluded. Keep the latest ready values of z0..3 across epochs.
    ops=raw*epochs
    deps=graph(ops,False)
    n=len(raw)
    active={i for i,o in enumerate(ops) if o[2] in 'XGIP'}
    pred={i:{p for p in deps[i] if p in active} for i in sorted(active)}
    children={i:[] for i in pred}
    for i in pred:
        for p in pred[i]:children[p].append(i)
    depth={}
    for i in reversed(pred):
        depth[i]=ops[i][3]+max((depth[t] for t in children[i] if t//n==i//n),default=0)
    count={i:len(vs) for i,vs in children.items()}
    # Reserve initial state. Stores are free consumers at readiness.
    start={f'zmm{i}':-1-i for i in range(4)}
    for i in list(pred):
        if i>=n:break
        for r in ops[i][0]:
            if r in start:pred[i].add(start[r])
    count.update(Counter(p for a in pred.values() for p in a if p<0))
    final=set(sorted(pred)[-4:])
    assert all(ops[i][2]=='G' for i in final)
    for i in final:count[i]+=1
    waiting={i for i,ps in pred.items() if all(p<0 for p in ps)}
    times={v:-5 for v in start.values()}
    live=set(times)
    peak=4
    t=0; prev=0
    todo=Counter(i//n for i in active)
    first=0
    while first<epochs:
        ready=[i for i in waiting if i//n<=first+1 and all(p in times and
               (p<0 or times[p]+ops[p][3]<=t) for p in pred[i])]
        ready.sort(key=lambda i:(i//n,bias*(i%n)-depth[i],i))
        group=set()
        used=0
        for _ in range(2):
            for i in ready:
                k=ops[i][2]
                slot='P' if k=='I' else k
                if slot!='X' and (slot in group or used+prev>=3):continue
                # No output register needed where a store is the only consumer.
                deaths=sum(count[p]==1 for p in pred[i])
                if len(live)-deaths+bool(count[i])>cap:continue
                group.add(slot)
                used+=slot!='X'
                for p in pred[i]:
                    count[p]-=1
                    if not count[p]:live.remove(p)
                if count[i]:live.add(i)
                peak=max(peak,len(live))
                times[i]=t
                waiting.remove(i);ready.remove(i)
                for j in children[i]:
                    if pred[j]<=times.keys():waiting.add(j)
                todo[i//n]-=1
                break
            else:break
        prev=used;t+=1
        while first<epochs and todo[first]==0:first+=1
        if group:last=t
        if t>locals().get('last',0)+16:return None
    # Independent verification of all RAW times and the shared-port constraint.
    batches=[Counter() for _ in range(t)]
    for i in pred:
        for p in pred[i]:
            assert p<0 or times[p]+ops[p][3]<=times[i]
        k=ops[i][2]
        batches[times[i]]['P' if k=='I' else k]+=1
    prev=0
    for batch in batches:
        assert sum(batch.values())<=2 and max(batch['G'],batch['P'])<=1
        used=batch['G']+batch['P']
        assert used+prev<=3
        prev=used
    assert live==final
    return max(times[i]+ops[i][3] for i in pred)/epochs,peak

if __name__=='__main__':
    assert __debug__
    ops=list(map(decode,insns()))
    for cap in [18,20,22,25,28,32,40,64]:
        results=[]
        for weight in [0,.01,.025,.05,.075,.1,.15,.2,.25,.3,.4,.5,.75,1,2,4]:
            result=trial(ops,cap,epochs=8,bias=weight)
            if result:results.append((*result,weight))
        if not results:print(cap,'no witness');continue
        _,_,weight=min(results)
        print('SSA cap',cap,'bias',weight,'cycles per epoch, peak',trial(ops,cap,bias=weight))
