from pathlib import Path
import subprocess, shlex
root=Path.cwd()
src=root.parent/'libreview/source'
cwd=src/'out/build/linux/frontend'
conf=cwd/'CMakeFiles/frontend_libOTe.dir'
c=(src/'frontend/SpinOtBench.cpp').read_text()
marker='auto wire=sendSocket.getOutbound();require(bool(wire));'
assert c.count(marker)==1
(root/'Wire.cpp').write_text(c.replace(marker,marker+' std::cout<<"bytes "<<wire->size()<<"\\n";'))
flags=[arg for line in (conf/'flags.make').read_text().splitlines() if line.startswith('CXX_') for arg in shlex.split(line.split(' = ',1)[1])]
ld=[arg for arg in shlex.split((conf/'link.txt').read_text()) if '--dependency-file' not in arg]
ld[ld.index('CMakeFiles/frontend_libOTe.dir/SpinOtBench.cpp.o')]=str(root/'Wire.o')
ld[ld.index('-o')+1]=str(root/'bin/wire')
for command in [['/usr/bin/c++',*flags,'-I'+str(src/'frontend'),'-c',str(root/'Wire.cpp'),'-o',str(root/'Wire.o')],ld]:
 print(shlex.join(command),flush=True)
 subprocess.run(command,cwd=cwd,check=True)
