from pathlib import Path
import shlex, subprocess, sys
root = Path.cwd()
for name, src in [('current', root.parent/'libreview/source'), ('old', root/'source')]:
    build = src/'out/build/linux/frontend'
    config = build/'CMakeFiles/frontend_libOTe.dir'
    flags = [a for line in (config/'flags.make').read_text().splitlines()
             if line.startswith('CXX_') for a in shlex.split(line.split(' = ',1)[1])]
    ld = shlex.split((config/'link.txt').read_text())
    libs = ld[ld.index('-o')+2:]
    command = ['/usr/bin/c++', *flags, str(root/'compare.cpp'), '-pthread', *libs, '-o', str(root/'bin'/name)]
    print(shlex.join(command), flush=True)
    subprocess.run(command, cwd=build, check=True)
