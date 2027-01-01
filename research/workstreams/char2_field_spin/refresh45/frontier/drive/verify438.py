from pathlib import Path
from hashlib import sha256
import tarfile,subprocess,io,statistics
import sys
import contextlib,os,runpy
from unittest.mock import patch
t=Path(sys.argv[1])
r={p.relative_to(t).as_posix():p.read_bytes() for p in t.rglob('*') if p.is_file()}
assert sha256(r['result.sha256']).hexdigest()=='feb90fb5ae81adc1c75f9830bc1254cab89da98a347f5c0da240e73b3f3a42f5'
def check(index,data):
    n=0
    for l in r[index].decode().splitlines():
        h,k=l.split()
        assert sha256(data[k]).hexdigest()==h,k
        n+=1
    print(index,n)
check('result.sha256',r)
for p in [*Path('.').glob('*'),*[Path('..')/k for k in ('emit16.py','dense.h','packed16.h','measure.cpp')],
          *[Path('../../native')/k for k in ('field.h','oracle.h','guard.sh','control.cpp','control.sh')],
          Path('../../../transfer37/roof/counters.h')]:
    if p.name in r and p.is_file() and p.suffix in ('.sh','.py','.h','.cpp'):assert p.read_bytes()==r[p.name],p
assert Path('../../../transfer37/pcs/gf37.cpp').read_bytes()==r['gf37.cpp']
data={}
for f,names in [["C:/Users/peter/.codex/artifacts/permute_conv/outer37-peach-J9rXCXLB","tune/gen_p3.S tune/outer_mix_cache1_1_128.S tune/outer_mix_wb_1_128.S tune/outer_scanPad1.S tune/map.inc shared/split.h shared/table.h shared/guard.sh"],["C:/Users/peter/.codex/artifacts/permute_conv/cosettiming37-peach-8HDKmnG8","check/pipe.S"],["C:/Users/peter/.codex/artifacts/permute_conv/spacing37-peach-CNo1h212","confirmrun/lanes.S confirmrun/outer.h confirmrun/flags.sh confirmrun/map.inc confirmrun/wrap.h confirmrun/decl.h sources.sha256"]]:
    with tarfile.open(f+'/peach.tar.gz') as a:
        for name in names.split(): data[name]=a.extractfile(name).read()
check('inherited.sha256',data)
prefix='spin/experiments/char2_field_spin/'
with tarfile.open(fileobj=io.BytesIO(subprocess.check_output(['git','-C','../../../../../..','archive','f0656bf4b8807ee942fb04fe41d064578b642fe6',prefix]))) as a:
    check('sources.sha256',{k.name[len(prefix):]:a.extractfile(k).read() for k in a if k.isfile()})


def hashes(file):
    return {k:h for h,k in (line.split() for line in r[file].decode().splitlines())}
def generated(*args):
    return subprocess.check_output([sys.executable,'-B',*args]).replace(b'\r\n',b'\n')
base=generated(t/'emit16.py','512','128')
for p in ('','release1/'):
    h=hashes(p+'confirm.build')
    assert sha256(base).hexdigest()==h['base.S']
    assert sha256(generated(t/p/'emit438.py')).hexdigest()==h['drive.S']
    assert generated(t/p/'confirm.py',t/p/'confirm.log')==r[p+'confirm.stats']
assert generated(t/'confirm.py',t/'repeat.log')==r['repeat.stats']
assert generated(t/'stats.py',t/'profile.log','cy','inst','loads','loadq','fpreg','fpsched','dram_fills')==r['profile.stats']
print('Both releases and reported statistics match')
# Rebuild the tuning assemblies in memory. Discard each one immediately.
os.chdir(t)
count=0
for i in range(1,28):
    p=f'a{i}/'
    if p+'build' not in r:
        assert i==5
        continue
    h=hashes(p+'build')
    args=r[p+'args'].decode().split()[3:]
    while args[0].isdigit():args.pop(0)
    sys.argv=['gen.py']+args
    output=io.StringIO()
    def checkinc(path,data):
        assert sha256(data.encode()).hexdigest()==h[str(path)]
    with patch.object(Path,'read_text',lambda path:base.decode()),patch.object(Path,'write_text',checkinc),contextlib.redirect_stdout(output):
        runpy.run_path(p+'gen.py')
    assert sha256(output.getvalue().encode()).hexdigest()==h['test.S'],p
    count+=1
print(count,'tuning assemblies match')
