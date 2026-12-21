from prepare import edit
from pathlib import Path
import shutil
for tx, side in enumerate(['Receiver','Sender']):
    path='low/libOTe/TwoChooseOne/Silent/SilentOtExt'+side+'.cpp'
    shutil.copyfile(path,'single-'+side+'.cpp')
    edit(path,'#include "Stream.h"','#include "Pipeline.h"')
    text=Path(path).read_text()
    a=text.index('            epoch_test::sender(' if tx else '            co_await chl.recv(msg);')
    b=text.index('            setTimePoint("transpose.begin");',a)
    one=text[a:b]
    pipeline='''            if (epoch_test::messageTrees) {
                auto& g=std::get<1>(mGenVar);
                if(g.mShare.size()!=mNumPartitions*mSizePer) throw RTE_LOC;
                auto pipe=std::make_unique<epoch_test::Pipeline>(*mSpin,g.mExpandCounter++);
'''
    if not tx:
        pipeline+='''                const auto pts=g.getPoints(PprfOutputFormat::ByTreeIndex);
                if(pts.size()!=mNumPartitions || mBaseC.size()!=pts.size()) throw RTE_LOC;
'''
    pipeline+='''                for(u64 j0=0;j0<mNumPartitions;j0+=epoch_test::messageTrees) {
                    const auto j1=std::min<u64>(j0+epoch_test::messageTrees,mNumPartitions);
                    span<u8> piece(msg.data()+16*j0,16*(j1-j0));
'''
    pipeline+=('''                    pipe->push<false>(g.mShare.data(),mB,mSizePer,mNumPartitions,j0,j1,
                        [&](size_t j,block*,block sum){
                            const auto x=sum^delta[j];
                            std::memcpy(msg.data()+16*j,&x,16);
                        });
                    if(!j0) setTimePoint("sender.first");
                    co_await chl.send(piece);
                }
                setTimePoint("sender.expand.pprf");
''' if tx else '''                    co_await chl.recv(piece);
                    pipe->push<true>(g.mShare.data(),mA,mSizePer,mNumPartitions,j0,j1,
                        [&](size_t j,block* tree,block sum){
                            block x;
                            std::memcpy(&x,msg.data()+16*j,16);
                            auto& leaf=tree[pts[j]];
                            leaf=((leaf^sum^x^mBaseA[j])&(AllOneBlock^OneBlock)) | block(mBaseC[j]);
                        });
                }
                setTimePoint("recver.expand.pprf");
                setTimePoint("recver.expand.bitPacking");
''')
    edit(path,one,pipeline+'            } else {\n'+one+'            }\n')
p='low/frontend/SpinOtBench.cpp'
shutil.copyfile(p,'single-frontend.cpp')
edit(p,'#include "Stream.h"','#include "Pipeline.h"')
a='    epoch_test::reference=cmd.isSet("reference");'
edit(p,a,a+'''
    epoch_test::messageTrees=cmd.getOr<unsigned>("chunk",0);
    if(epoch_test::messageTrees) require(epoch_test::treesPerTile>0);
''')
edit(p,'<<stage(st,"sender.expand.start","sender.expand.pprf")','<<stage(st,"sender.expand.start",epoch_test::messageTrees?"sender.first":"sender.expand.pprf")')

