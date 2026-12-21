"""Build lifecycle checks against the libOTe sources without benchmark probes."""
from pathlib import Path
import concurrent.futures,shlex,shutil,subprocess

root=Path.cwd()
base=root/'adapter'
clean=root/'check-src'
shutil.copytree('../old/full/libOTe',clean/'libOTe')
for patch in [root.parent/'delivery/libote_banked.patch',root/'libote_composed.patch']:
    subprocess.run(['git','apply',str(patch)],cwd=clean,check=True)
src=(base/'frontend/SpinOtBench.cpp').read_text()
start=src.index('    if(cmd.isSet("check"))')
end=src.index('}catch(const std::exception& e)',start)
(clean/'SpinOtBench.cpp').write_text(src[:start]+r'''
    base(s,r,bases,delta);
    const auto counter=sg->mExpandCounter;
    const auto seed=s.mCodeSeed;
    auto reject=[](auto job) {
        try { macoro::sync_wait(std::move(job)); }
        catch(const std::invalid_argument&) { return; }
        throw std::runtime_error("accepted invalid parameters");
    };
    reject(spin_ot::sendRandom(s,sent,delta,sockets[0],{16,24,127}));
    reject(spin_ot::receiveRandom(r,choices,received,sockets[1],{0,24,128}));
    reject(spin_ot::sendRandom(s,sent,delta^OneBlock,sockets[0]));
    reject(spin_ot::receiveRandom(r,choices,received,sockets[1],{16,0,128}));
    require(s.hasBaseCors() && r.hasBaseCors() && sg->mExpandCounter==counter &&
            rg->mExpandCounter==counter && s.mCodeSeed==seed && r.mCodeSeed==seed);
    std::cout<<"preflight ok"<<std::endl;
    auto tx=spin_ot::sendRandom(s,sent,delta,sockets[0],{1,7,128});
    auto rx=spin_ot::receiveRandom(r,choices,received,sockets[1],{19,7,3968});
    auto both=macoro::sync_wait(macoro::when_all_ready(std::move(tx),std::move(rx)));
    std::get<0>(both).result();
    std::get<1>(both).result();
    for(u64 i=0;i<k;++i) require(received[i]==sent[i][choices[i]]);
    require(!s.hasBaseCors() && !r.hasBaseCors());
    std::cout<<"reuse and consume ok"<<std::endl;
    base(s,r,bases,delta);
    macoro::sync_wait(sockets[0].close());
    macoro::sync_wait(sockets[1].close());
    auto failed=[](auto job) {
        try { macoro::sync_wait(std::move(job)); }
        catch(const std::exception& e) { std::cout<<e.what()<<std::endl; return; }
        throw std::runtime_error("closed transfer succeeded");
    };
    failed(spin_ot::receiveRandom(r,choices,received,sockets[1]));
    require(!r.isConfigured() && !r.mSpin);
    failed(spin_ot::sendRandom(s,sent,delta,sockets[0]));
    require(!s.isConfigured() && !s.mSpin);
    std::cout<<"interrupted batch cleared on both peers"<<std::endl;
    return 0;
''' + src[end:])
build=base/'out/build/linux'
commands=[shlex.split(x) for x in Path('stage.log').read_text().splitlines() if x.startswith('/usr/bin/c++ ')]
def run(cmd,wd):
    print(shlex.join(cmd),flush=True)
    subprocess.run(cmd,cwd=wd,check=True)
def compile(name):
    cmd,=[c for c in commands if '-c' in c and c[c.index('-c')+1].endswith('/'+name)]
    i=cmd.index('-c')+1
    file=Path(cmd[i]).relative_to(base)
    cmd[i]=str(clean/name if file.parts[0]=='frontend' else clean/file)
    cmd[1:1]=['-I'+str(clean),'-I'+str(base/'frontend')]
    obj=str(clean/(name+'.o'))
    cmd[cmd.index('-o')+1]=obj
    run(cmd,build/file.parts[0])
    return obj
with concurrent.futures.ThreadPoolExecutor(3) as pool:
    objs=list(pool.map(compile,['SpinOtBench.cpp','SilentOtExtSender.cpp','SilentOtExtReceiver.cpp']))
link,=[c for c in commands if str(root/'pair-asm') in c]
link[link.index('-o')+1]=str(clean/'check')
i=next(i for i,x in enumerate(link) if x.endswith('/SpinOtBench.cpp.o'))
link[i:i+1]=objs
run(link,build/'frontend')

