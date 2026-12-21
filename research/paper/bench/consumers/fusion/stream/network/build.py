"""Build only the three experimental translation units against the paired build."""
from pathlib import Path
import subprocess, shlex, concurrent.futures, sys
root=Path.cwd()
epoch=root.parent/'epoch'
for name in ['Stream.h','advance.o']:
    (root/name).write_bytes((epoch/name).read_bytes())
for side in ['Sender','Receiver']:
    p=epoch/f'low/libOTe/TwoChooseOne/Silent/SilentOtExt{side}.cpp'
    s=p.read_text().replace('#include "Pipeline.h"', '#include "Tiles.h"')
    a=s.index('            std::vector<u8> msg(mNumPartitions*sizeof(block));')
    b=s.index('            setTimePoint("transpose.begin");',a)
    s=s[:a]+Path(side.lower()+'.inc').read_text().rstrip()+'\n'+s[b:]
    Path(p.name).write_text(s)
f=epoch/'low/frontend/SpinOtBench.cpp'
s=f.read_text().replace('#include "Pipeline.h"', '#include "Tiles.h"\n#include "Relay.h"')
def change(a,b):
    global s
    assert s.count(a)==1,a
    s=s.replace(a,b)
change('    if(epoch_test::messageTrees) require(epoch_test::treesPerTile>0);','''    epoch_test::buffered=cmd.isSet("buffered");
    require(bool(epoch_test::messageTrees)==bool(epoch_test::treesPerTile));
    require(!epoch_test::buffered || epoch_test::messageTrees);''')
change('        auto pair=cp::LocalAsyncSocket::makePair();','''        const unsigned rtt=cmd.getOr<unsigned>("rtt",0);
        pin(4);
        link_test::Link relay(rtt);
        pin(15);
        (void)relay.ping();
        for(int i=0;i<5;++i) std::cout<<"ping "<<relay.ping()<<"\\n";
        auto pair=relay.sockets();
        Clock::time_point senderDone,receiverDone;''')
change('            s.hash(sent,ChoiceBitPacking::True,streaming);\n        };','''            s.hash(sent,ChoiceBitPacking::True,streaming);
            co_await pair[0].flush();
            senderDone=Clock::now();
        };''')
change('            r.hash(choices,received,ChoiceBitPacking::True);\n        };','''            r.hash(choices,received,ChoiceBitPacking::True);
            receiverDone=Clock::now();
        };''')
a=s.index('            if(round>=5) std::cout<<"wall "')
b=s.index('        }\n        std::cout<<"verified',a)
s=s[:a]+r'''            if(audit) {
                RandomOracle ro(sizeof(block));
                ro.Update(sent.data(),sent.size()); ro.Update(received.data(),received.size());
                ro.Update(choices.data(),choices.sizeBytes());
                block digest;ro.Final(digest);
                std::cout<<"audit "<<round<<" "<<digest<<"\n";
            }
            if(round>=5) std::cout<<"wall "<<ms(begin,end)<<" "<<ms(begin,senderDone)
                <<" "<<ms(begin,receiverDone)<<" "
                <<stage(st,"sender.expand.start",epoch_test::messageTrees?"sender.first":"sender.expand.pprf")<<" "
                <<stage(rt,"recver.expand.start",epoch_test::messageTrees?"receiver.first":"recver.expand.pprf")<<"\n";
'''+s[b:]
Path(f.name).write_text(s)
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
with concurrent.futures.ThreadPoolExecutor(3) as ex:
    list(ex.map(compile,sys.argv[1:] or names))
cmd=shlex.split(next(x for x in lines if ' -o ' in x and '/piped ' in x))
cmd=[str(root/Path(a).name) if a.endswith('.o') else a for a in cmd]
cmd[cmd.index('-o')+1]=str(root/'bench')
run(cmd,epoch/'low/out/build/linux/frontend')
