"""Summarize raw, nonmultiplexed per-core counter trials. Run in tests/."""
from pathlib import Path
from collections import defaultdict
from statistics import median
counts={'band':752,'service':484,'pair':1632,'ring':1632,'replay':1356,'layout':1296}
def check(test):
    rows=defaultdict(list)
    marks=[]
    for l in Path(test+'.log').read_text().splitlines():
        if l.startswith('#'):
            marks.append(l)
            continue
        name,sz,n,g,r,ns,cy,x,y,z=l.split()
        sz,n,g,r,ns,cy,x,y,z=map(int,(sz,n,g,r,ns,cy,x,y,z))
        assert n>0 and ns>0 and cy>0
        rec=rows[name,sz,g]
        assert len(rec)==r
        rec.append((ns/1e6,n/ns,cy/n,x/n,y/n,z/n))
    assert sum(map(len,rows.values()))==counts[test]
    if test in ('pair','ring'):
        assert len(marks)==96
        for l in marks:
            _,_,name,_,_,h=l.split()
            assert h==('13486928174275369050' if name=='full' else '7634578198093166312')
    if test=='layout':
        assert len(marks)==24 and all(l.endswith('13486928174275369050') for l in marks)
    if test=='replay':assert len(marks)==17
    data=defaultdict(lambda:defaultdict(list))
    for (name,size,g),trials in rows.items():
        passes=test in ('layout','ring','pair')
        key=name,0 if passes else size
        data[key][g].append(tuple(map(median,zip(*trials))))
    for (name,size),gs in data.items():
        expect=6 if test in ('pair','ring') else 3 if test=='layout' else 1
        assert all(len(x)==expect for x in gs.values())
        m={g:list(map(median,zip(*trials))) for g,trials in gs.items()}
        assert set(m)==({0,1,2,3,4,5} if test in ('layout','replay') else {0,1,2,5})
        byte=test=='band' and name not in ('plain','burst','h4','h16','h64')
        ms,rate,cost=m[5][:3]
        c=[64*z for g in (0,1,2) for z in m[g][3:]]
        extra=[] if 3 not in m else m[3][3:]+m[4][3:]
        vals=[ms,rate if byte else (121.5*rate if name in ('plain','burst','h4','h16','h64') or test in ('pair','ring') else 0),cost,*c,*m[5][3:],*extra]
        print(test,name,size,'B' if byte else 'input',*(f'{v:.5f}' for v in vals))
print('suite name size unit ms GBs cycles DRAM_B L2_B CCX_B PFmiss_B PFhit_B DCmiss_B PFcmd_B DC_B fill_B inst noretire brmiss [FPreg FPsched LDQ MAB WCB STQ]')
for test in counts:check(test)
print('timing rows',sum(counts.values()))
