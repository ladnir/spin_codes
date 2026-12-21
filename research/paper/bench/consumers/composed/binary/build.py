"""Build in an overlay of the uninstrumented composed libOTe checkout."""
from pathlib import Path
import shlex,shutil,difflib,subprocess
root=Path.cwd()
parent=root.parent/'finalcomposed'
base=parent/'check-src'
overlay=root/'include'
path=Path('libOTe/Tools/Spin')
(overlay/path).mkdir(parents=True,exist_ok=True)
source=(base/path/'SpinRandomOt.h').read_text()
def edit(a,b):
    global source
    assert source.count(a)==1,a
    source=source.replace(a,b)
edit('    block delta;','    block delta;\n    u64 count() const { return out.size(); }')
edit('    BitVector& choices;', '    BitVector& choices;\n    u64 count() const { return out.size(); }\n    void prepare(u64 k) const { choices.resize(k); }')
edit('hash.out.size()!=k','hash.count()!=k')
edit('hash.choices.resize(k);','hash.prepare(k);')
(overlay/path/'SpinRandomOt.h').write_text(source)
shutil.copyfile('SpinBinary.h',overlay/path/'SpinBinary.h')
with open('libote_binary.patch','w') as f:
    for file in ['SpinRandomOt.h','SpinBinary.h']:
        name=str(path/file)
        old=base/name
        if not old.exists():
            print('diff --git a/'+name+' b/'+name+'\nnew file mode 100644',file=f)
        f.writelines(difflib.unified_diff(old.read_text().splitlines(True) if old.exists() else [],
            (overlay/name).read_text().splitlines(True),'a/'+name if old.exists() else '/dev/null','b/'+name))
subprocess.run(['git','apply','--check',str(root/'libote_binary.patch')],cwd=base,check=True)
commands=[shlex.split(x) for x in (parent/'checks.log').read_text().splitlines() if x.startswith('/usr/bin/c++ ')]
compile,=[c for c in commands if '-c' in c and c[c.index('-c')+1].endswith('/SpinOtBench.cpp')]
link,=[c for c in commands if str(base/'check') in c]
compile[1:1]=['-I'+str(overlay)]
compile[compile.index('-c')+1]=str(root/'BinaryBench.cpp')
compile[compile.index('-o')+1]=str(root/'bench.o')
link[link.index(str(base/'SpinOtBench.cpp.o'))]=str(root/'bench.o')
link[link.index('-o')+1]=str(root/'bench')
link[link.index(str(parent/'asm/libspin.a'))]=str(parent/'cpp/libspin.a')
for cmd in [compile,link]:
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,cwd=parent/'adapter/out/build/linux/frontend',check=True)
# The normal executable above links the unmodified SPIN library.
control=link.copy()
control[control.index('-o')+1]=str(root/'control')
control[1:1]=[str(root/'Fallback.cpp'),'-Wl,--wrap=_ZNK4spin15PreparedEncoder23supports_reverse_streamEv']
print(shlex.join(control),flush=True)
subprocess.run(control,cwd=parent/'adapter/out/build/linux/frontend',check=True)
