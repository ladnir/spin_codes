"""Stage the adapter in an isolated copy of the pinned libOTe benchmark."""
from pathlib import Path
import concurrent.futures,difflib,shlex,shutil,subprocess
root=Path.cwd()
origin=root.parent/'low'
stage=root/'adapter'
source=stage/'libOTe'
if not stage.exists():shutil.copytree(origin,stage,symlinks=True)
def stage_file(name):
    p=source/name
    shutil.copyfile(origin/'libOTe'/name,p)
    return p
def edit(p,a,b):
    s=p.read_text()
    assert s.count(a)==1,a
    p.write_text(s.replace(a,b))
p=stage_file('Tools/Spin/SpinCode.h')
a='    void transpose(span<block> x) {'
edit(p,a,'''    auto reverseStream() { return encoder().reverse_stream(mBlocks); }

'''+a)
p=stage_file('Tools/Pprf/StationaryPprf.h')
a='template<bool NT = false, bool ClearLow = false>'
edit(p,a,a[:-1]+', bool Ahead = false>')
edit(p,'if constexpr (NT) {\n                    constexpr u64 ahead','if constexpr (NT || Ahead) {\n                    constexpr u64 ahead')
p=stage_file('TwoChooseOne/Silent/SilentOtExtReceiver.cpp')
s=p.read_text()
a=s.index('\t\tOC_NOINLINE void hashReceiverStreaming')
b=s.index('\n#endif',a)
fn=s[a:b].replace('u64 count)','u64 count,u64 offset=0)').replace(
 'auto* bits = choices.data();','auto* bits = choices.data()+offset/8;').replace('choices[i','choices[offset+i')
h=source/'Tools/Spin/ReceiverHash.h'
h.write_text('''#pragma once
#include "libOTe/config.h"
#include "cryptoTools/Common/Defines.h"
#if defined(ENABLE_SPIN) && defined(OC_ENABLE_VAES) && defined(ENABLE_AVX512) && defined(ENABLE_BMI2) && (defined(__x86_64__) || defined(_M_X64))
#include "libOTe/Tools/Pprf/StationaryPprf.h"
#include "cryptoTools/Common/BitVector.h"
namespace osuCrypto::details {
'''+fn.replace('const AES&','const osuCrypto::AES&').replace('OC_NOINLINE void','OC_NOINLINE inline void')+'\n}\n#endif\n')
p.write_text('#include "libOTe/Tools/Spin/ReceiverHash.h"\n'+s[:a]+'\t\tusing details::hashReceiverStreaming;\n'+s[b:])
shutil.copyfile('SpinRandomOt.h',source/'Tools/Spin/SpinRandomOt.h')
with open('libote_composed.patch','w') as out:
    for file in ['Tools/Spin/SpinCode.h','Tools/Pprf/StationaryPprf.h','TwoChooseOne/Silent/SilentOtExtReceiver.cpp','Tools/Spin/ReceiverHash.h','Tools/Spin/SpinRandomOt.h']:
        name='libOTe/'+file
        old=origin/name
        if not old.exists():out.write('diff --git a/'+name+' b/'+name+'\nnew file mode 100644\n')
        out.writelines(difflib.unified_diff(old.read_text().splitlines(True) if old.exists() else [],
            (stage/name).read_text().splitlines(True),'a/'+name if old.exists() else '/dev/null','b/'+name))
subprocess.run(['git','apply','--check',str(root/'libote_composed.patch')],cwd=origin,check=True)
# Keep the old control and setup check, replace only the timed endpoint calls.
frontend=stage/'frontend/SpinOtBench.cpp'
shutil.copyfile('../network/Relay.h','Relay.h')
s=Path('../network/SpinOtBench.cpp').read_text().replace('#include "Tiles.h"','#include "libOTe/Tools/Spin/SpinRandomOt.h"')
a=s.index('    epoch_test::treesPerTile=')
b=s.index('    cp::BufferingSocket',a)
s=s[:a]+'''    const bool audit=cmd.isSet("audit");
    require(cmd.isSet("wall") && paired && !regular && streaming);
    const spin_ot::Schedule sendSchedule{cmd.getOr<unsigned>("tile",16),cmd.getOr<unsigned>("chunk",24),cmd.getOr<unsigned>("output",16384)};
    auto recvSchedule=sendSchedule;
    recvSchedule.treesPerTile=cmd.getOr<unsigned>("rxTile",sendSchedule.treesPerTile);
'''+s[b:]
s=s.replace(' && !epoch_test::reference','')
s=s.replace('co_await s.silentSendInplace(delta,k,ps,pair[0]);','co_await spin_ot::sendRandom(s,sent,delta,pair[0],sendSchedule);')
s=s.replace('            s.hash(sent,ChoiceBitPacking::True,streaming);\n            co_await pair[0].flush();','')
s=s.replace('co_await r.silentReceiveInplace(k,pr,pair[1],ChoiceBitPacking::True);','co_await spin_ot::receiveRandom(r,choices,received,pair[1],recvSchedule);')
s=s.replace('            r.hash(choices,received,ChoiceBitPacking::True);\n            receiverDone','            receiverDone')
s=s.replace('epoch_test::messageTrees?"sender.first":"sender.expand.pprf"','"sender.first"').replace('epoch_test::messageTrees?"receiver.first":"recver.expand.pprf"','"receiver.first"')
assert 'epoch_test' not in s
frontend.write_text(s)
def rewrite(s):
    return s.replace(str(origin),str(stage)).replace(str(root.parent/'spin/include'),str(root/'spin/include'))
def run(args,wd=root):
    print(shlex.join(args),flush=True)
    subprocess.run(args,cwd=wd,check=True)
lines=Path('../lowbuild.log').read_text().splitlines()
build=stage/'out/build/linux'
def compile(line):
    args=shlex.split(rewrite(line))
    args.insert(1,'-I'+str(root))
    args.append("-Wno-fatal-errors")
    run(args,build/('frontend' if line.endswith('/SpinOtBench.cpp') else 'libOTe'))
jobs=[x for x in lines if x.startswith('/usr/bin/c++') and ' -c ' in x]
assert len(jobs)>4
with concurrent.futures.ThreadPoolExecutor(7) as ex:
    list(ex.map(compile,jobs))
# ar qc appends to existing files. The copied tree already has a library.
(build/'libOTe/liblibOTe.a').unlink(missing_ok=True)
for line in (build/'libOTe/CMakeFiles/libOTe.dir/link.txt').read_text().splitlines():
    run(shlex.split(rewrite(line)),build/'libOTe')
members=subprocess.check_output(['ar','t',str(build/'libOTe/liblibOTe.a')],text=True).splitlines()
assert members.count("SilentOtExtReceiver.cpp.o")==members.count("SilentOtExtSender.cpp.o")==1
for d in ['asm','cpp']:
    args=shlex.split(rewrite(Path('../final-links.log').read_text().splitlines()[0]))
    args=[str(root/d/'libspin.a') if x.endswith('/libspin.a') else x for x in args]
    args[args.index('-o')+1]=str(root/('pair-'+d))
    run(args,build/'frontend')
