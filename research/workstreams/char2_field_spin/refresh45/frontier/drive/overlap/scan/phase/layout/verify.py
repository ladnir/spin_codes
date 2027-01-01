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
assert sha256((root/'result.sha256').read_bytes()).hexdigest()=='52479763e222c11365bd7d03c0357b76af58f6a952c8bf92f217ca8f4376261a'
h=hashes('result.sha256')
for name in h:check(name,(root/name).read_bytes(),h)
for folder,files in [
    ('.','setup.sh layout.h emit_layout.py test_layout.cpp sweep.sh rotated.h verify_layout.cpp profile_layout.cpp release.sh repeat_layout.sh locality.cpp positions.py positions.sh summary.py'),
    ('..','phase.h tune.py spread.py'),
    ('../..','gen.py trial.cpp inner.h'),
    ('../../..','emit_mix.py mixed.h'),
    ('../../../..','emit438.py fast438.h stats.py confirm.py'),
    ('../../../../..','emit16.py measure.cpp packed16.h dense.h'),
    ('../../../../../../native','guard.sh field.h oracle.h'),
    ('../../../../../../../transfer37/roof','counters.h')]:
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
d=hashes('setup.build')
check('base.S',run('emit16.py','512','128'),d)
check('trial.inc',Path('measure.cpp').read_bytes().split(b'int main(')[0],d)
streams['drive.S']=run('emit438.py').decode()
check('drive.S',streams['drive.S'].encode(),d)
emit('emit_mix.py',[],d,'final.S')
streams['scan.S']=emit('gen.py',['release'],d,'scan.S')
streams['phase.S']=emit('tune.py',['release','keep_perm_w4_s15'],d,'phase.S')
streams['spread.S']=emit('spread.py',['release','0_20_3_2_0_8'],d,'spread.S')
for i in range(1,11):
    p=f's{i}/'
    if i in (2,5):
        assert not Path(p+'build').exists()
        continue
    args=Path(p+'args').read_text().split()
    emit(p+'emit_layout.py',args[args.index('ref'):],hashes(p+'build'),'layout.S')
release=hashes('c1/build')
for k in d:
    if k!='trial.inc':assert d[k]==release[k]
streams['rotated.S']=emit('emit_layout.py',['release'],release,'rotated.S')
for name in ('old','rot'):
    emit('positions.py',[name],hashes(name+'.build'),'pos.S')
assert Path('old.addr').read_bytes()==Path('rot.addr').read_bytes()
assert len(Path('rot.addr').read_text().splitlines())==16
assert not any(w in Path('c1/abi').read_text() for w in ('call','xmm','ymm','zmm'))
print('Parent, eight sweep assemblies, release and both placement assemblies reproduced')
for log,stats,n in [('c1/log','c1/stats',5),('repeat.log','repeat.stats',3),('new.log','new.stats',5)]:
    check(stats,run('confirm.py',log),h)
    rows=[r.split() for r in Path(log).read_text().splitlines() if r.startswith('ms ')]
    assert len(rows)==len({tuple(r[1:6]) for r in rows})==n*256
check('c1/counts',run('stats.py','c1/pmc',*'cy inst fpreg fpsched loadq storeq dram_demand l2_fills L1D_miss_L2'.split()),h)
summary=run('summary.py')
check('summary.stats',summary,h)
print(summary.decode())
