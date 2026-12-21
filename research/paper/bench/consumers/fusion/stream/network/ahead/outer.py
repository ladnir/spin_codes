"""Add a benchmark-only tiled consumer of the generated outer stage."""
from pathlib import Path
import json,shlex,subprocess,shutil
from build import epoch,root,run

def change(file,a,b):
    p=Path(file)
    s=p.read_text()
    assert s.count(a)==1,a
    p.write_text(s.replace(a,b))

def prepare():
    shutil.copytree(epoch/'spin/include/spin','spin',dirs_exist_ok=True)
    h='spin/PreparedEncoder.h'
    a='    ReverseView reverseView(Workspace&) const;'
    change(h,a,a+'\n    void outputTile(ReverseView,void*,std::size_t,std::size_t) const;')
    f='SpinOtBench.cpp'
    a='    epoch_test::cacheLead=cmd.isSet("cacheLead");'
    change(f,a,a+'''
    epoch_test::txOuter=cmd.getOr<unsigned>("txOuter",0);
    epoch_test::rxOuter=cmd.getOr<unsigned>("rxOuter",0);
    require(streaming && paired && cmd.isSet("wall") && k>=524288 && k<=2097152);
    require(!((k | epoch_test::txOuter | epoch_test::rxOuter)%128));''')
    for role,b,side in [('Sender','B','tx'),('Receiver','A','rx')]:
        p='SilentOtExt'+role+'.cpp'
        a='mSpin->finishReverse(m'+b+'.data());'
        change(p,a,'if(!epoch_test::'+side+'Outer) '+a)
    p='SilentOtExtSender.cpp'
    a='// Dispatch once, outside the hot loop. This is not a coroutine;'
    change(p,a,Path('send_hash.inc').read_text()+'\n            '+a)
    p='SilentOtExtReceiver.cpp'
    s=Path(p).read_text()
    a=s.index('OC_NOINLINE void hashReceiverStreaming')
    b=s.index('#endif',a)
    fn=s[a:b].replace('u64 count)','u64 count,u64 offset=0)').replace(
        'auto* bits = choices.data();','auto* bits = choices.data()+offset/8;').replace('choices[i','choices[offset+i')
    Path(p).write_text(s[:a]+fn+s[b:])
    a='hashReceiverStreaming(mAesFixedKey, r, m, choices, mRequestNumOts);'
    change(p,a,Path('recv_hash.inc').read_text().strip()+' '+a)

if __name__=='__main__':
    from build import link
    prepare()
    entry=next(x for x in json.loads((epoch/'asm/compile_commands.json').read_text()) if x['file'].endswith('/PreparedEncoder.cpp'))
    args=shlex.split(entry['command'])
    args[1:1]=['-I'+str(root),'-I'+str(epoch/'spin/src')]
    args[args.index('-o')+1]='outer.o'
    args[-1]='outer.cpp'
    run(args)
    link('outerbench',['outer'])
