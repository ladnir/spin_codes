"""Check the paired runs and report medians of process medians in milliseconds."""
from pathlib import Path
import hashlib, json, sys
from statistics import median

def load(path):
    k,variant,triple,n,rtt,tail,rep=path.stem.split("-")
    lines=path.read_text().splitlines()
    assert lines[-1]=="verified" and len(lines)==int(n)+2
    times,traffic=[],[]
    for i,line in enumerate(lines[1:-1]):
        tag,j,t,b,ot,vole=line.split()
        assert tag=="batch" and int(j)==i and float(t)>0
        assert (int(ot)>0)==(variant!="stationary")
        assert (int(vole)>0)==(variant=="stationary")
        times.append(float(t))
        traffic.append(int(b))
    assert len(set(traffic[1:]))==1
    key=("triples" if int(triple) else "ole",int(k),int(rtt))
    return key,variant,int(rep),dict(ping=float(lines[0].split()[1]),first_bytes=traffic[0],
           repeat_bytes=traffic[1],times=times)

def main(root):
    modes=("prior","cpp","asm","stationary")
    cases={}
    for f in sorted((root/"confirm").glob("*.log")):
        key,mode,rep,row=load(f)
        group=cases.setdefault(key,{}).setdefault(mode,[])
        assert len(row["times"])==22 and rep==len(group)
        group.append(row)
    assert len(cases)==9
    checks=[load(f) for f in sorted((root/"audit").glob("*.log"))]
    assert len(checks)==24 and sum(len(v["times"]) for _,_,_,v in checks)==96
    for backend in ("asm","cpp"):
        text=(root/"audit"/("bench-"+backend+".txt")).read_text().splitlines()
        assert text[0]=="legacy reference matched"
        assert [int(x.split()[1]) for x in text if x.startswith("matched ")]==[524288,786432,1048576,1048832,1310720,2097152]
    out=dict(units="OT count, added RTT us, elapsed ms, coproto bytes",audit_batches=96,measured_batches=0,cases=[])
    for key,group in sorted(cases.items()):
        assert set(group)==set(modes)
        print(*key,end="  ")
        for variant in modes:
            rows=group[variant]
            assert len(rows)==4
            out["measured_batches"]+=sum(len(r["times"]) for r in rows)
            print(variant,"%.3f/%.3f"%(median(r["times"][0] for r in rows),
                  median(median(r["times"][1:]) for r in rows)),end="  ")
        print()
        for variant in ("asm","cpp"):
            for a,b in zip(group[variant],group["prior"]):
                assert a["repeat_bytes"]==b["repeat_bytes"]
                assert a["first_bytes"]==b["first_bytes"]+18
        out["cases"].append(dict(kind=key[0],ots=key[1],added_rtt_us=key[2],runs=group))
    if (root/"manifest.sha256").is_file():
        out["sha256"]={name:hashlib.sha256((root/name).read_bytes()).hexdigest() for name in
            ["regularstream.tar.zst","manifest.sha256","machine.txt","build.py","measure.sh",
             "libote_regular.patch","RegularTiles.h","Reference.h","Mixed.cpp","spinbuild.sh",
             "include/libOTe/Tools/Spin/SpinBinary.h","bench-cpp","bench-asm","bench-control","inputs/bench"]}
        out["inputs"]={Path(p).name:h for h,p in (line.split() for line in (root/"inputs/archives.sha256").read_text().splitlines())}
    print(out["measured_batches"],"measured")
    if len(sys.argv)>2:
        Path(sys.argv[2]).write_text(json.dumps(out,indent=2)+"\n",newline="\n")

if __name__=="__main__":
    main(Path(sys.argv[1] if len(sys.argv)>1 else "."))

