"""Verify evidence in memory. Run from this folder with Python -B."""
import contextlib,io,os,runpy,sys,subprocess
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

if not __debug__:raise RuntimeError("Enable assertions")
root=Path(sys.argv[1]).resolve()
def hashes(name):
    return {k:h for h,k in (s.split() for s in (root/name).read_text().splitlines())}
def check(name,data,h):
    assert sha256(data).hexdigest()==h[name],name
assert sha256((root/'result.sha256').read_bytes()).hexdigest()=='8c564ade0382595d81f74496d8a89ed04c9251204c752887ab3148c416250c5c'
h=hashes('result.sha256')
for name in h:check(name,(root/name).read_bytes(),h)
for folder,files in [
    ('.','streams.py streams.h screen.cpp sweep.sh batch.h profile.cpp check.cpp release.sh place.py place.sh repeat.sh summary.py'),
    ('..','emit_layout.py rotated.h setup.sh'),
    ('../..','phase.h tune.py spread.py'),
    ('../../..','gen.py trial.cpp inner.h'),
    ('../../../..','emit_mix.py mixed.h'),
    ('../../../../..','emit438.py fast438.h stats.py confirm.py'),
    ('../../../../../..','emit16.py measure.cpp packed16.h dense.h'),
    ('../../../../../../../native','guard.sh field.h oracle.h'),
    ('../../../../../../../../transfer37/roof','counters.h')]:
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
release=hashes('c1/build')
streams['rotated.S']=emit('emit_layout.py',['release'],release,'rotated.S')
for i in range(1,21):
    p=f's{i}/'
    args=Path(p+'args').read_text().split()
    emit(p+'streams.py',args[args.index('ref'):],hashes(p+'build'),'extra.S')
streams['output.S']=emit('streams.py',['release','t1_b2_f12_batch'],release,'output.S')
for name in ('original','batch'):
    emit('place.py',[name],hashes(name+'.build'),'placement.S')
assert Path('original.addr').read_bytes()==Path('batch.addr').read_bytes()
assert len(Path('batch.addr').read_text().splitlines())==32
assert not any(w in Path('c1/abi').read_text() for w in ('call','xmm','ymm','zmm'))
print('Parent, 20 sweep assemblies, release and both placement assemblies reproduced')
for log,stats,n in [('c1/log','c1/stats',5),('repeat.log','repeat.stats',3),('unseen.log','unseen.stats',5)]:
    check(stats,run('confirm.py',log),h)
    rows=[r.split() for r in Path(log).read_text().splitlines() if r.startswith('ms ')]
    assert len(rows)==len({tuple(r[1:6]) for r in rows})==n*256
check('c1/counts',run('stats.py','c1/pmc',*'cy inst fpreg fpsched loadq storeq dram_demand l2_fills L1D_miss_L2'.split()),h)
summary=run('summary.py')
check('summary.stats',summary,h)
print(summary.decode())
