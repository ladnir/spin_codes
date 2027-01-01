"""Replay compact evidence. Run from the overlap folder with -B."""
import contextlib,io,os,runpy,subprocess,sys
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch
from statistics import median

if not __debug__:raise RuntimeError("Enable checks")
root=Path(sys.argv[1]).resolve()
def hashes(f):
    return {k:h for h,k in (row.split() for row in (root/f).read_text().splitlines())}
def check(k,b,h):
    assert sha256(b).hexdigest()==h[k],k
h=hashes('result.sha256')
assert sha256((root/'result.sha256').read_bytes()).hexdigest()=='ba2c1bd33a29a60a8e141643010d7113911a9e76416072324421fafb3b0fc7ca'
for f in h:check(f,(root/f).read_bytes(),h)
for folder,files in [('.', 'gen.py go.sh trial.cpp isolate.sh split.cpp check.cpp check.sh emit_mix.py mixed.h repeat.sh profile_mix.cpp'),
                     ('..','emit438.py fast438.h stats.py confirm.cpp confirm.py'),
                     ('../..','measure.cpp emit16.py dense.h packed16.h'),
                     ('../../../native','guard.sh oracle.h field.h'),
                     ('../../../../transfer37/roof','counters.h')]:
    for f in files.split():check(f,(Path(folder)/f).read_bytes(),h)
print(len(h),'hashes and source checks passed')
os.chdir(root)
def generate(*args):
    return subprocess.check_output([sys.executable,'-B',*args]).replace(b'\r\n',b'\n')
base=generate('emit16.py','512','128')
drive=generate('emit438.py')
release=hashes('c2/build')
check('base.S',base,release)
check('drive.S',drive,release)
check('trial.inc',Path('measure.cpp').read_bytes().split(b'int main(')[0],release)
for i in range(1,12):
    p=f'b{i}/'
    args=Path(p+'args').read_text().split()[2:]
    while args[0].isdigit():args.pop(0)
    expected=hashes(p+'build')
    def writer(path,data):check(str(path),data.encode(),expected)
    sys.argv=['gen.py']+args
    buf=io.StringIO()
    with patch.object(Path,'read_text',lambda p:drive.decode()),patch.object(Path,'write_text',writer),contextlib.redirect_stdout(buf),contextlib.redirect_stderr(io.StringIO()):
        runpy.run_path(p+'gen.py')
    check('mix.S',buf.getvalue().encode(),expected)
with patch.object(Path,'read_text',lambda p:drive.decode()),contextlib.redirect_stdout(io.StringIO()) as buf:
    runpy.run_path('emit_mix.py')
check('final.S',buf.getvalue().encode(),release)
print('11 sweep assemblies, parent kernels, and release reproduced')
for log,stats,ns in [('c2/log','c2/stats',5),('repeat.log','repeat.stats',3)]:
    check(stats,generate('confirm.py',log),h)
    records=[line.split() for line in Path(log).read_text().splitlines() if line.startswith('ms ')]
    assert len({tuple(r[1:5]+[r[5]]) for r in records})==ns*256
    for m in '01':
        times=sorted(float(r[6]) for r in records if r[2]==m and r[5]=='1')
        print(log,m,len(times),'median',median(times),'p95',times[(len(times)*95+99)//100-1],
              'below 4ms',sum(x<4 for x in times),'max',max(times))
check('profile.stats',generate('stats.py','profile.log',*'cy inst loads stores loadq storeq fpreg fpsched dram_fills l2_fills'.split()),h)
print('timings and profile summaries reproduced')
