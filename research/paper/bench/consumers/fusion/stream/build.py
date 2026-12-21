import shlex, subprocess, concurrent.futures
from pathlib import Path
root=Path.cwd()
def rewrite(s):
    return s.replace(str(root.parent/'low'),str(root/'low')).replace(
        str(root.parent/'spin/include'),str(root/'spin/include'))
def run(args,wd=root):
    print(shlex.join(args),flush=True)
    subprocess.run(args,cwd=wd,check=True)

logs=Path('../lowbuild.log').read_text().splitlines()
def compile(name):
    line=next(x for x in logs if ' -c ' in x and x.endswith('/'+name+'.cpp'))
    cmd=shlex.split(rewrite(line))
    cmd[1:1]=['-I'+str(root),'-I'+str(root/'spin/include')]
    cmd[cmd.index('-o')+1]=name+'.o'
    run(cmd)
names=['SilentOtExtSender','SilentOtExtReceiver','SpinOtBench']
with concurrent.futures.ThreadPoolExecutor(3) as ex:
    list(ex.map(compile,names))
args=shlex.split(rewrite(Path('../final-links.log').read_text().splitlines()[0]))
args=[x for x in args if not x.endswith('.o')]
args[1:1]=[str(root/(x+'.o')) for x in names+['advance']]
args=[str(root/'asm/libspin.a') if x.endswith('/libspin.a') else x for x in args]
args[args.index('-o')+1]=str(root/'stream')
run(args,root/'low/out/build/linux/frontend')
