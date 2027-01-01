"""Verify evidence in memory. Run from this folder with Python -B."""
from equivalent import equivalent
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
assert sha256((root/'result.sha256').read_bytes()).hexdigest()=='731492c4de33556123f848c25ab1205b4d7c63b39e707d78c311e0572400917c'
h=hashes('result.sha256')
for name in h:check(name,(root/name).read_bytes(),h)
for folder,files in [
    ('.','init.sh bf.py run.sh test.cpp equivalent.py refresh.h validate.cpp pmc.cpp release.sh repeat.sh labels place.py place.sh positions.py summary.py'),
    ('..','diag.py diag.h setup_diag.sh'),
    ('../..','streams.py batch.h'),
    ('../../..','emit_layout.py rotated.h setup.sh'),
    ('../../../..','phase.h tune.py spread.py'),
    ('../../../../..','gen.py trial.cpp inner.h'),
    ('../../../../../..','emit_mix.py mixed.h'),
    ('../../../../../../..','emit438.py fast438.h stats.py confirm.py'),
    ('../../../../../../../..','emit16.py measure.cpp packed16.h dense.h'),
    ('../../../../../../../../../native','guard.sh field.h oracle.h'),
    ('../../../../../../../../../../transfer37/roof','counters.h')]:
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
streams['candidate.S']=emit('diag.py',['release','d_h5_a8_b2_split1_s3_x3_end1_q22_splitq1_y1_z1_g3'],release,'candidate.S')
for i in range(1,15):
    p=f's{i}/'
    args=Path(p+'args').read_text().split()
    emit(p+'bf.py',args[args.index('ref'):],hashes(p+'build'),'extra.S')
streams['output.S']=emit('streams.py',['release','t1_b2_f12_batch'],release,'output.S')
for label in Path('labels').read_text().splitlines():
    name,flags=label.split()
    build=hashes(name+'.build')
    streams['picked.S']=emit('bf.py',['release',flags],build,'picked.S')
    if name!='orig':equivalent(streams['candidate.S'],streams['picked.S'])
    emit('place.py',[name],build,'placement.S')
    assert Path(name+'.addr').read_bytes()==Path('orig.addr').read_bytes()
assert len(Path('orig.addr').read_text().splitlines())==16
check('positions.stats',run('positions.py'),h)
for d in ['c1','c2','c3']:
    build=hashes(d+'/build')
    args=['release',Path(d+'/args').read_text().split()[1]]
    emit(d+'/bf.py',args,build,'refresh.S')
    equivalent(streams['candidate.S'],emit('bf.py',args,build,'refresh.S'))
    assert not any(w in Path(d+'/abi').read_text() for w in ('call','xmm','ymm','zmm'))
    check(d+'/counts',run('stats.py',d+'/pmc',*'cy inst fpreg fpsched loadq storeq backend_slots frontend_slots loads'.split()),h)
print('Parent, 14 screens, three releases and six placement assemblies reproduced. Symbolic checks passed.')
for log,stats,n in [(d+'/log',d+'/stats',5) for d in ['c1','c2','c3']]+[('repeat.log','repeat.stats',3),('unseen.log','unseen.stats',5)]:
    check(stats,run('confirm.py',log),h)
    rows=[r.split() for r in Path(log).read_text().splitlines() if r.startswith('ms ')]
    assert len(rows)==len({tuple(r[1:6]) for r in rows})==n*256

summary=run('summary.py')
check('summary.stats',summary,h)
print(summary.decode())
