"""Overlay the pinned binary-session sources, rebuild the affected endpoints and link."""
from pathlib import Path
import concurrent.futures,difflib,shlex,shutil,subprocess
root=Path.cwd()
parent=root.parent/'finalcomposed'
base=parent/'check-src'
prev=root.parent/'binaryauto'
inc=root/'include'
lib=inc/'libOTe'
shutil.copytree(base/'libOTe',lib,dirs_exist_ok=True)
shutil.copytree(prev/'include/libOTe',lib,dirs_exist_ok=True)
p=lib/'Tools/Pprf/RegularPprf.h'
s=p.read_text()
def edit(a,b,n=1):
    global s
    assert s.count(a)==n,(a,s.count(a))
    s=s.replace(a,b)
edit('namespace osuCrypto\n{','namespace osuCrypto\n{\n\tnamespace spin_ot::detail { struct RegularTiles; }')
edit('class RegularPprfSender : public PprfSender<F, CoeffCtx> {','class RegularPprfSender : public PprfSender<F, CoeffCtx> {\n\t\tfriend struct spin_ot::detail::RegularTiles;')
edit('\t\tOC_NOINLINE void expandPhysicalEight(', '\t\ttemplate<bool Tile=false>\n\t\tOC_NOINLINE void expandPhysicalEight(')
edit('expandFromTop<PprfOutputFormat::ByPhysicalIndex>(tops','expandFromTop<PprfOutputFormat::ByPhysicalIndex,Tile>(tops')
edit('template<PprfOutputFormat Format>\n\t\tOC_NOINLINE void expandFromTop','template<PprfOutputFormat Format,bool Tile=false>\n\t\tOC_NOINLINE void expandFromTop')
edit('template<PprfOutputFormat Format, bool ClearLow = false>','template<PprfOutputFormat Format, bool ClearLow = false, bool Tile=false>')
edit('auto storeLeaf = [&]', 'const u64 row=Tile ? (treeIdx & 7) : treeIdx;\n\t\t\tauto storeLeaf = [&]',2)
edit('treeIdx * mDomain + physicalLeaf','row * mDomain + physicalLeaf',3)
edit('output.begin() + treeIdx * mDomain','output.begin() + row * mDomain',2)
edit('output.data() + treeIdx * mDomain','output.data() + row * mDomain',2)
edit('mStreamLeaves && Format ==','!Tile && mStreamLeaves && Format ==')
p.write_text(s)
p=lib/'Tools/Spin/SpinBinary.h'
s=p.read_text()
edit('#include "libOTe/Tools/Spin/SpinRandomOt.h"','#include "libOTe/Tools/Spin/RegularTiles.h"')
edit('bool stream=false;','bool stream=false;\n    bool first=true;')
edit('            // Layout 1 fixes the reverse order and 24 corrections per frame.\n            co_await detail::run(peer,hash,socket,Schedule{16,24,16384});',
'''            if(stationary) co_await detail::run(peer,hash,socket,Schedule{16,24,16384});
            else co_await detail::RegularTiles::run(peer,hash,rng,socket);''')
edit('            const bool first=stationary && !std::get<1>(peer.mGenVar).mExpanded;\n','')
edit('        // The stationary base extension', '''        // Regular SPIN uses one fixed full plan, including the first batch.
        if(first && !stationary) {
            const u8 local=spin::PreparedEncoder::supports_full_stream(k) &&
                detail::RegularTiles::supported(peer);
            co_await socket.send(u8(local));
            // The buffered offer travels while we build the fixed encoder.
            SpinCode::prepare(peer.mSpin,k,peer.mCodeSeed,peer.mNoiseDist);
            u8 remote=0;
            co_await socket.recv(remote);
            if(remote>1) throw std::runtime_error("unknown regular layout");
            stream=bool(remote) && local;
            first=false;
        }
        // The stationary base extension''')
edit('stream=local && remote;','stream=local && remote;\n                first=false;')
p.write_text(s)
shutil.copyfile('RegularTiles.h',lib/'Tools/Spin/RegularTiles.h')
with open('libote_regular.patch','w') as f:
    for file in ['Tools/Spin/SpinBinary.h','Tools/Pprf/RegularPprf.h','Tools/Spin/RegularTiles.h']:
        name='libOTe/'+file
        old=(prev/'include' if file.endswith('SpinBinary.h') else base)/name
        if not old.exists(): print('diff --git a/'+name+' b/'+name+'\nnew file mode 100644',file=f)
        f.writelines(difflib.unified_diff(old.read_text().splitlines(True) if old.exists() else [],
            (inc/name).read_text().splitlines(True),'a/'+name if old.exists() else '/dev/null','b/'+name))
commands=[shlex.split(x) for x in (parent/'checks.log').read_text().splitlines() if x.startswith('/usr/bin/c++ ')]
def run(cmd,wd):
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,cwd=wd,check=True)
build=parent/'adapter/out/build/linux'
source=(prev/'BinaryBench.cpp').read_text()
source=source.replace('int main(int argc,char** argv) {','''#include "Reference.h"
int main(int argc,char** argv) {
    if(argc==2) {
        for(auto k:{524288,786432,1048576,1048832,1310720,2097152}) compareRegular(k);
        return 0;
    }''')
(root/'Bench.cpp').write_text(source)
def compile(name):
    cmd,=[c.copy() for c in commands if '-c' in c and c[c.index('-c')+1].endswith('/'+name)]
    cmd[1:1]=['-I'+str(inc),'-I'+str(root/'spin/include')]
    frontend=name=='SpinOtBench.cpp'
    source=root/'Bench.cpp' if frontend else lib/'TwoChooseOne/Silent'/name
    cmd[cmd.index('-c')+1]=str(source)
    cmd[cmd.index('-o')+1]=str(root/(name+'.o'))
    run(cmd,build/('frontend' if frontend else 'libOTe'))
names=['SpinOtBench.cpp','SilentOtExtSender.cpp','SilentOtExtReceiver.cpp']
with concurrent.futures.ThreadPoolExecutor(3) as pool:
    list(pool.map(compile,names))
link,=[c for c in commands if str(base/'check') in c]
for name in names: link[link.index(str(base/(name+'.o')))]=str(root/(name+'.o'))
for variant in ['cpp','asm','control']:
    cmd=link.copy()
    cmd[cmd.index('-o')+1]=str(root/('bench-'+variant))
    cmd[cmd.index(str(parent/'asm/libspin.a'))]=str(root/('asm' if variant=='asm' else 'cpp')/'libspin.a')
    if variant=='control':
        cmd[1:1]=[str(prev/'Fallback.cpp'),str(root/'Mixed.cpp'),'-Wl,--wrap=_ZN4spin15PreparedEncoder20supports_full_streamEm','-Wl,--wrap=_ZNK4spin15PreparedEncoder23supports_reverse_streamEv']
    run(cmd,build/'frontend')
