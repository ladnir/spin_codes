"""Read the paired logs and separate process-level stage times from uninstrumented timings."""
from pathlib import Path
from statistics import median
import json, hashlib, sys

columns=['total','startup_and_base','tree','leaves','choice','frame_io','push','outer','hash','other']

def read(f):
    k,t,rtt,rep,mode=f.stem.split('-',4)
    k=int(k)
    lines=f.read_text().splitlines()
    assert lines[0].startswith('ping ') and lines[-1]=='verified'
    batches=[l.split() for l in lines if l.startswith('batch ')]
    assert [int(b[1]) for b in batches]==list(range(19))
    assert len({b[3] for b in batches[1:]})==1
    assert all(int(b[4])>0 and int(b[5])==0 for b in batches)
    times=[float(b[2]) for b in batches[1:]]
    row=dict(ping_ms=float(lines[0].split()[1]),first_ms=float(batches[0][2]),
             repeat_ms=median(times),repeat_bytes=int(batches[1][3]),base_ots=int(batches[1][4]))
    phases=[list(map(int,l.split()[1:])) for l in lines if l.startswith('phase ')]
    if mode.endswith("probe"):
        assert [a[0] for a in phases]==list(range(19))
        for role,i in [('sender',1),('receiver',14)]:
            geom=phases[0][i:i+3]
            assert all(a[i:i+3]==geom and len(a)==27 for a in phases)
            trees,width,padded=geom
            assert trees==128 and trees*width==2*k and 1<<(width-1).bit_length()==padded
            fields=[a[i+3:i+13] for a in phases[1:]]
            assert all(sum(v[1:])==v[0] and min(v)>=0 for v in fields)
            row[role]={c:median(v)/1e6 for c,v in zip(columns,zip(*fields))}
            row[role]["transpose"]=median(v[6]+v[7] for v in fields)/1e6
            row[role]["expansion"]=median(v[2]+v[3] for v in fields)/1e6
            row['geometry']=geom
    else:
        assert not phases
    return (k,int(t),int(rtt)),mode,int(rep),row

def main(root):
    for name in ['probe','fuse','packed','packed-probe']:
        text=(root/f'audit/{name}.txt').read_text().splitlines()
        if name.startswith('packed'): assert text[0]=='leaf-checks 2035'
        assert sum(x.startswith('matched ') for x in text)==(13 if name.startswith('packed') else 6)
    data=dict(units="paired ms, K OTs, added RTT us, bytes from both endpoints",
              stages=[],confirm=[])
    for section,reps,cases,modes in [('stages',3,5,['probe','packed-probe']),('confirm',6,11,['base','fuse','packed'])]:
        groups={}
        for f in sorted((root/section).glob('*.log')):
            key,m,r,row=read(f)
            g=groups.setdefault(key,{}).setdefault(m,[])
            assert r==len(g)
            g.append(row)
        assert len(groups)==cases
        for (k,t,rtt),runs in sorted(groups.items()):
            assert set(runs)==set(modes) and all(len(x)==reps for x in runs.values())
            assert len({v['repeat_bytes'] for rr in runs.values() for v in rr})==1
            print(k,'T' if t else 'O',rtt,*[round(median(x['repeat_ms'] for x in runs[m]),4) for m in modes])
            if section=='stages':
                for m in modes:
                    for side in ['receiver','sender']:
                        print(m,side,*[round(median(v[side][c] for v in runs[m]),3)
                            for c in ['tree','leaves','choice','frame_io','transpose','hash']])
            else:
                print("  paired savings",*[round(a["repeat_ms"]-b["repeat_ms"],3)
                     for a,b in zip(runs["base"],runs["packed"])])
            data[section].append(dict(ots=k,kind='triples' if t else 'ole',added_rtt_us=rtt,runs=runs))
    if (root/'manifest.sha256').exists():
        names=['manifest.sha256','compact.tar.zst','libote_compact.patch','build.py','measure.sh','Probe.h',
               'LeafCheck.h','machine.txt','inputs/bench-cpp','fuse/bench','packed/bench','probe/bench','packed-probe/bench']
        data['sha256']={x:hashlib.sha256((root/x).read_bytes()).hexdigest() for x in names}
        data['prerequisites']={Path(p).name:h for h,p in (x.split() for x in (root/'inputs/archives.sha256').read_text().splitlines())}
    if len(sys.argv)>2:
        Path(sys.argv[2]).write_text(json.dumps(data,indent=2)+'\n',newline='\n')

if __name__=='__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path('.'))
