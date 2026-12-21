"""Build the prefix experiment next to the unchanged TCP benchmark."""
from pathlib import Path
import shutil
root=Path.cwd()
prior=root.parent/'network'
for name in ['Relay.h','Stream.h','advance.o']:
    shutil.copyfile(prior/name,name)
s=(prior/'Tiles.h').read_text()
marker='    void finish() const {'
assert s.count(marker)==1
Path('Tiles.h').write_text(s.replace(marker,Path('prefix.inc').read_text()+marker))
for side in ['Sender','Receiver']:
    p=prior/('SilentOtExt'+side+'.cpp')
    s=p.read_text().replace('#include "Tiles.h"','#include "Ahead.h"')
    part=side.lower()+'.inc'
    old=(prior/part).read_text().rstrip()
    assert s.count(old)==1
    Path(p.name).write_text(s.replace(old,Path(part).read_text().rstrip()))
s=(prior/'SpinOtBench.cpp').read_text().replace('#include "Tiles.h"','#include "Ahead.h"')
a='    epoch_test::buffered=cmd.isSet("buffered");'
assert s.count(a)==1
s=s.replace(a,a+'''
    epoch_test::txLead=cmd.getOr<unsigned>("txLead",0);
    epoch_test::rxLead=cmd.getOr<unsigned>("rxLead",0);
    epoch_test::cacheLead=cmd.isSet("cacheLead");
    require(epoch_test::buffered && epoch_test::messageTrees && epoch_test::treesPerTile);
    require(epoch_test::txLead>=s.mNumPartitions ||
            epoch_test::txLead%epoch_test::messageTrees==0);
''')
a='<<stage(rt,"recver.expand.start",epoch_test::messageTrees?"receiver.first":"recver.expand.pprf")'
assert s.count(a)==1
Path('SpinOtBench.cpp').write_text(s.replace(a,a+'<<" "<<stage(rt,"recver.expand.start","receiver.ready")'))
import shlex, subprocess, concurrent.futures, sys
epoch=root.parent/"epoch"
def run(args,wd=root):
    print(shlex.join(args),flush=True)
    subprocess.run(args,cwd=wd,check=True)
lines=(epoch/'pipebuild.log').read_text().splitlines()
names=['SpinOtBench','SilentOtExtReceiver','SilentOtExtSender']
def compile(name):
    line=next(s for s in lines if ' -c ' in s and s.endswith('/'+name+'.cpp'))
    args=shlex.split(line)
    args[1:1]=['-I'+str(root),'-I'+str(Path(args[-1]).parent)]
    args[-1]=name+'.cpp'
    run(args)
def link(binary,extra):
    with concurrent.futures.ThreadPoolExecutor(3) as ex:
        list(ex.map(compile,sys.argv[1:] or names))
    cmd=shlex.split(next(x for x in lines if ' -o ' in x and '/piped ' in x))
    cmd=[str(root/Path(a).name) if a.endswith('.o') else a for a in cmd]
    cmd[1:1]=[str(root/(a+'.o')) for a in extra]
    cmd[cmd.index('-o')+1]=str(root/binary)
    run(cmd,epoch/'low/out/build/linux/frontend')
if __name__=="__main__": link("bench",[])

