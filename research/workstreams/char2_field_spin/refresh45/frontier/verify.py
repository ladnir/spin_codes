from pathlib import Path
from hashlib import sha256
import tarfile,subprocess,io,statistics
import sys
from compare import compare
t=Path(sys.argv[1])
r={p.relative_to(t).as_posix():p.read_bytes() for p in t.rglob('*') if p.is_file()}
assert sha256(r['result.sha256']).hexdigest()=='4e1ec0792e456e8c9fcdc00581387f19cb0a1cf6b7cc935b40d448fbd3c82d58'
def check(index,data):
    n=0
    for l in r[index].decode().splitlines():
        h,k=l.split()
        assert sha256(data[k]).hexdigest()==h,k
        n+=1
    print(index,n)
check('result.sha256',r)
for p in [*Path('.').glob('*'),*Path('../native').glob('*')]:
    if p.name in r and p.is_file() and p.suffix in ('.sh','.py','.h','.cpp'):assert p.read_bytes()==r[p.name],p
assert Path('../../transfer37/pcs/gf37.cpp').read_bytes()==r['gf37.cpp']
data={}
for f,names in [["C:/Users/peter/.codex/artifacts/permute_conv/outer37-peach-J9rXCXLB","tune/gen_p3.S tune/outer_mix_cache1_1_128.S tune/outer_mix_wb_1_128.S tune/outer_scanPad1.S tune/map.inc shared/split.h shared/table.h shared/guard.sh"],["C:/Users/peter/.codex/artifacts/permute_conv/cosettiming37-peach-8HDKmnG8","check/pipe.S"],["C:/Users/peter/.codex/artifacts/permute_conv/spacing37-peach-CNo1h212","confirmrun/lanes.S confirmrun/outer.h confirmrun/flags.sh confirmrun/map.inc confirmrun/wrap.h confirmrun/decl.h sources.sha256"]]:
    with tarfile.open(f+'/peach.tar.gz') as a:
        for name in names.split(): data[name]=a.extractfile(name).read()
check('inherited.sha256',data)
prefix='spin/experiments/char2_field_spin/'
with tarfile.open(fileobj=io.BytesIO(subprocess.check_output(['git','-C','../../../../..','archive','f0656bf4b8807ee942fb04fe41d064578b642fe6',prefix]))) as a:
    check('sources.sha256',{k.name[len(prefix):]:a.extractfile(k).read() for k in a if k.isfile()})


def generate(path,*args):
    return subprocess.check_output([sys.executable,'-B',path,*args]).replace(b'\r\n',b'\n')
obj={}
for line in r['assembly.sha256'].decode().splitlines():
    _,p=line.split()
    if p=='large/fast.S':
        obj[p]=generate(t/'push/emit.py')
    else:
        run,geo,_=p.split('.')
        script=t/'original/emit16.py' if run in ('check','first') else t/'emit16.py'
        obj[p]=generate(script,*geo.split('_'))
check('assembly.sha256',obj)
for name in ['match.log','burst.log','pilot/match.log']:
    print(name)
    compare(lambda p:r[p].decode().splitlines(),name)
