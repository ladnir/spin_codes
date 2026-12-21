"""Summarize a serial run of measure.sh, preserving cold and cumulative costs."""
import hashlib
from itertools import accumulate
import json
from pathlib import Path
from statistics import median
import sys

modes = ["regular", "fallback_control", "stationary"]

def read(path):
    k, mode, triple, n, rtt, uneven, run = map(int, path.stem.split("-"))
    lines = path.read_text().splitlines()
    assert lines[0].startswith("ping ") and lines[-1] == "verified"
    assert len(lines) == n + 2
    times, traffic = [], []
    for i, line in enumerate(lines[1:-1]):
        tag, seq, time, wire, ot, vole = line.split()
        assert tag == "batch" and int(seq) == i
        assert (int(ot) == 0) == (mode != 0)
        assert (int(vole) == 0) == (mode == 0)
        times.append(float(time))
        traffic.append(int(wire))
    assert len(set(traffic[1:])) == 1
    key = ("triple" if triple else "ole", k, rtt)
    return key, modes[mode], run, dict(
        ping_ms=float(lines[0].split()[1]), first_ms=times[0],
        repeat_ms=median(times[1:]), first_bytes=traffic[0], repeat_bytes=traffic[1],
        next_base_ots=int(ot), next_base_voles=int(vole), batches_ms=times)


def earlier(a, b):
    # First batch at which a remains ahead through the last observation.
    last = max((i for i,(x,y) in enumerate(zip(a,b)) if x >= y), default=-1)
    return last+2 if last+1 < len(a) else None


def main(root):
    assert (root/"audit/legacy.txt").read_text().strip() == "legacy reference matched"
    audit = [read(p) for p in (root/"audit").glob("*.log")]
    assert len(audit) == 18
    # Stationary corrections use 13 frames here, versus a single frame
    # when a peer cannot stream. Each extra frame has an 8-byte header.
    traffic = {(key,mode):record["repeat_bytes"] for key,mode,_,record in audit}
    for key,mode,_,record in audit:
        if mode == "stationary":
            assert record["repeat_bytes"] == traffic[key,"fallback_control"] + 12*8
    mixed = [read(p) for p in (root/"mixed").glob("*.log")]
    assert len(mixed)==8
    for (kind,k,rtt),mode,cpu,record in mixed:
        assert record["repeat_bytes"] == traffic[(kind,1048832,0),"fallback_control"]
        if k==1048832:
            assert cpu in (7,15)
        else:
            assert k in (262144,2097408)
    audit += mixed
    groups = {}
    for log in sorted((root/"confirm").glob("*.log")):
        key, mode, run, record = read(log)
        rows = groups.setdefault(key, {}).setdefault(mode, [])
        assert run == len(rows)
        rows.append(record)
    assert len(groups) == 6
    output = {"units":"OT count, added RTT in us, wall ms, combined coproto bytes",
              "audit_batches":sum(len(v["batches_ms"]) for _,_,_,v in audit),
              "measured_batches":0, "cases":[]}
    for (kind, k, rtt), data in sorted(groups.items()):
        assert set(data)==set(modes)
        entry = dict(kind=kind, ots=k, added_rtt_us=rtt, runs=data)
        totals = {}
        print(kind,k,rtt)
        for mode in modes:
            rows = data[mode]
            assert len(rows) == 6
            totals[mode] = list(map(median,zip(*(list(accumulate(row["batches_ms"])) for row in rows))))
            output["measured_batches"] += sum(len(row["batches_ms"]) for row in rows)
            print(mode,*(round(median(row[col] for row in rows),3) for col in
                    ("first_ms","repeat_ms","first_bytes","repeat_bytes")),round(totals[mode][-1],3))
        entry["stationary_ahead_from_batch"]=earlier(totals["stationary"],totals["regular"])
        entry["paired_ahead_from_batch"]=[earlier(list(accumulate(s["batches_ms"])),list(accumulate(r["batches_ms"])))
             for s,r in zip(data["stationary"],data["regular"])]
        print("ahead",entry["stationary_ahead_from_batch"],entry["paired_ahead_from_batch"])
        output["cases"].append(entry)
    if (root/"extended").is_dir():
        groups = {}
        for log in sorted((root/"extended").glob("*.log")):
            key, mode, run, record = read(log)
            rows = groups.setdefault(key, {}).setdefault(mode, [])
            assert run == len(rows)
            rows.append(record)
        assert len(groups)==2
        output["extended"]=[]
        for (kind,k,rtt),data in sorted(groups.items()):
            assert set(data)=={"regular","stationary"}
            totals={}
            for mode,rows in data.items():
                assert len(rows)==4
                totals[mode]=list(map(median,zip(*(list(accumulate(row["batches_ms"])) for row in rows))))
                output["measured_batches"]+=sum(len(row["batches_ms"]) for row in rows)
                print(k,rtt,mode,median(r["repeat_ms"] for r in rows),totals[mode][-1])
            ahead=earlier(totals["stationary"],totals["regular"])
            paired=[earlier(list(accumulate(s["batches_ms"])),list(accumulate(r["batches_ms"])))
                    for s,r in zip(data["stationary"],data["regular"])]
            print("extended ahead",ahead,paired)
            output["extended"].append(dict(kind=kind, ots=k, added_rtt_us=rtt, runs=data,
                                           stationary_ahead_from_batch=ahead,paired_ahead_from_batch=paired))
    if (root/"manifest.sha256").is_file():
        paths=["manifest.sha256","binaryauto.tar.zst","bench","machine.txt","build.py","measure.sh","libote_binary.patch","SpinBinary.h","BinaryBench.cpp"]
        paths += ["control","extend.sh","Fallback.cpp","report.py"]
        output["sha256"]={name:hashlib.sha256((root/name).read_bytes()).hexdigest() for name in paths}
        output["inputs"]={Path(p).name:h for h,p in (line.split() for line in (root/"inputs/archives.sha256").read_text().splitlines())}
    print(output["audit_batches"],output["measured_batches"])
    if len(sys.argv)>2:
        Path(sys.argv[2]).write_text(json.dumps(output,indent=2)+"\n", newline="\n")


if __name__ == "__main__":
    main(Path(sys.argv[1] if len(sys.argv)>1 else "."))

