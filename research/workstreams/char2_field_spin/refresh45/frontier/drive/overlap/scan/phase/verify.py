"""Verify evidence in memory. Run from this folder with Python -B."""
import contextlib,io,os,runpy,sys,subprocess
from hashlib import sha256
from pathlib import Path
from statistics import median
from unittest.mock import patch

if not __debug__:raise RuntimeError("Enable assertions")
root=Path(sys.argv[1]).resolve()
def hashes(name):
    return {k:h for h,k in (s.split() for s in (root/name).read_text().splitlines())}
def check(name,data,h):
    assert sha256(data).hexdigest()==h[name],name
assert sha256((root/'result.sha256').read_bytes()).hexdigest()=='ecd09679e04ade5923a8f13bc1d7221412319bedc8f7dcca9314047a7a4d7583'
h=hashes('result.sha256')
for name in h:check(name,(root/name).read_bytes(),h)
for folder,files in [
    ('.','attribute.sh placement.sh bench.sh counter.cpp checkphase.cpp diagnose.sh hint.sh isolate.py isolate.sh paired.sh phase.h repeat.sh slow.py spread.py sweep.sh test.cpp tune.py'),
    ('..','gen.py trial.cpp inner.h'),
    ('../..','emit_mix.py mixed.h'),
    ('../../..','emit438.py fast438.h stats.py confirm.py'),
    ('../../../..','emit16.py measure.cpp packed16.h dense.h'),
    ('../../../../../native','guard.sh field.h oracle.h'),
    ('../../../../../../transfer37/roof','counters.h')]:
    for name in files.split():check(name,(Path(folder)/name).read_bytes(),h)
print(len(h),'hashes and sources verified')
os.chdir(root)
def run(*args):
    return subprocess.check_output([sys.executable,'-B',*args]).replace(b'\r\n',b'\n')
streams={}
def emit(script,args,build,key):
    sys.argv=[script]+args
    def writer(path,data):
        check(str(path),data.encode(),build)
    with patch.object(Path,'read_text',lambda p:streams[str(p)]),patch.object(Path,'write_text',writer),contextlib.redirect_stdout(io.StringIO()) as b,contextlib.redirect_stderr(io.StringIO()),contextlib.suppress(SystemExit):
        runpy.run_path(script)
    check(key,b.getvalue().encode(),build)
    return b.getvalue()
d=hashes('diag.build')
check('base.S',run('emit16.py','512','128'),d)
check('trial.inc',Path('measure.cpp').read_bytes().split(b'int main(')[0],d)
streams['drive.S']=run('emit438.py').decode()
check('drive.S',streams['drive.S'].encode(),d)
emit('emit_mix.py',[],d,'final.S')
streams['scan.S']=emit('gen.py',['release'],d,'scan.S')
v='pair_b3_d1_v4_r3_p130_s11_e2_g24_o4_tern_l56_t2_u0'
emit('gen.py',['ref']+[v+'_pad'+str(i) for i in (0,16,24,32,48,52,56,57,58,59,60,61,62,63)]+[v+'_ahead1'],d,'diag.S')
for typ,count,script,key in [('b',15,'tune.py','tune.S'),('h',3,'spread.py','hint.S')]:
    for i in range(1,count+1):
        folder=f'{typ}{i}/'
        args=Path(folder+'args').read_text().split()
        emit(folder+script,args[args.index('ref'):],hashes(folder+'build'),key)
release=hashes('c1/build')
_,p,s=Path('c1/args').read_text().split()
for prefix in ('c1/',''):
    emit(prefix+'tune.py',['release',p],release,'phase.S')
    emit(prefix+'spread.py',['release',s],release,'spread.S')
print('Parent, diagnostic, 18 sweep assemblies and selected release regenerated')
for label in ('space','route','keys','tuned'):
    assert Path(label+'.addr').read_bytes()==Path('plain.addr').read_bytes()
logs=[str(f) for pattern in ['diag?.log','p[1-4]*.log','plain.log','tuned.log','a*.log'] for f in sorted(Path('.').glob(pattern))]
check('slow.stats',run('slow.py',*logs),h)
check('c1/counts',run('stats.py','c1/pmc',*'cy inst fpreg fpsched loadq storeq dram_demand l2_fills'.split()),h)
for log,stats,n in [('c1/log','c1/stats',5),('repeat.log','repeat.stats',3),('new.log','new.stats',3)]:
    check(stats,run('confirm.py',log),h)
    records=[r.split() for r in Path(log).read_text().splitlines() if r.startswith('ms ')]
    assert len(records)==len({tuple(r[1:6]) for r in records})==n*256
    for mode in '01':
        x=sorted(float(r[6]) for r in records if r[2]==mode and r[5]=='1')
        print(log,mode,len(x),'median',median(x),'p95',x[(95*len(x)+99)//100-1],
              'below 3.6',sum(t<3.6 for t in x),'over 3.9',sum(t>3.9 for t in x),'max',max(x))
print('Timing and counter summaries reproduced')
