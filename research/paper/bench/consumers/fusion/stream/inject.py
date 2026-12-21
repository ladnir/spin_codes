from prepare import edit
from pathlib import Path
import shutil

# Isolate the steady-state, semi-honest, packed benchmark. Activation is
# bilateral and explicit. The ordinary first batch creates both seed caches.
for tx, side in enumerate(['Receiver','Sender']):
    path='low/libOTe/TwoChooseOne/Silent/SilentOtExt'+side+'.cpp'
    shutil.copyfile('../'+path,path)
    edit(path,'namespace osuCrypto\n{','#include "Stream.h"\n\nnamespace osuCrypto\n{')
    code=Path(path).read_text()
    start=code.index('\t\t// Allocate and expand the B vector' if tx else '\t\t// Expand PPRF to generate sparse vector')
    end=code.index('\t\tsetTimePoint("'+('sender' if tx else 'recver')+'.expand.dualEncode");',start)
    old=code[start:end]
    branch='''        if (epoch_test::treesPerTile && mGenVar.index()==1 && std::get<1>(mGenVar).mExpanded)
        {
            if (mSecurityType!=SilentSecType::SemiHonest || mDebug ||
                mLpnMultType!=MultType::Spin || mPprfFormat!=PprfOutputFormat::ByTreeIndex ||
                mNoiseDist!=SdNoiseDistribution::Stationary || '''
    branch+=('delta.size()!=mNumPartitions' if tx else 'type!=ChoiceBitPacking::True || mBaseA.size()!=mNumPartitions')
    branch+=''') throw RTE_LOC;
            std::vector<u8> msg(mNumPartitions*sizeof(block));
            SpinCode::prepare(mSpin,mRequestNumOts,mCodeSeed,mNoiseDist);
'''
    branch+=('''            mB.resize(mNoiseVecSize);
            (void)prng.get<block>();
            epoch_test::sender(std::get<1>(mGenVar),*mSpin,mB,mSizePer,delta,msg);
            setTimePoint("sender.expand.pprf");
            co_await chl.send(std::move(msg));
            setTimePoint("transpose.begin");
            mSpin->finishReverse(mB.data());
''' if tx else '''            mA.resize(mNoiseVecSize);
            co_await chl.recv(msg);
            epoch_test::receiver(std::get<1>(mGenVar),*mSpin,mA,mSizePer,mBaseA,mBaseC,msg);
            setTimePoint("recver.expand.pprf");
            setTimePoint("recver.expand.bitPacking");
            setTimePoint("transpose.begin");
            mSpin->finishReverse(mA.data());
''')
    branch+='''            setTimePoint("transpose.end");
            mCodeSeed=mAesFixedKey.hashBlock(mCodeSeed);
        }
        else
        {
'''
    edit(path,old,branch+old+'        }\n')
    letter='B' if tx else 'A'
    a='mSpin->transpose(m'+letter+');'
    text=Path(path).read_text()
    assert a in text
    Path(path).write_text(text.replace(a,'if(epoch_test::reference) epoch_test::reverseEpochs(m'+letter+');\n                '+a,1))

p='low/frontend/SpinOtBench.cpp'
shutil.copyfile('../'+p,p)
edit(p,'#include "SpinBench.h"','#include "SpinBench.h"\n#include "Stream.h"')
a='    cp::BufferingSocket sendSocket,recvSocket;'
edit(p,a,'''    epoch_test::treesPerTile=cmd.getOr<unsigned>("tile",0);
    epoch_test::reference=cmd.isSet("reference");
    const bool audit=cmd.isSet("audit");
    if(epoch_test::treesPerTile || epoch_test::reference)
        require(!regular && paired && !(epoch_test::treesPerTile && epoch_test::reference));
'''+a)
a='        if(round>=5) {sender.push_back(a);receiver.push_back(b);}'
edit(p,a,'''        if(audit) {
            RandomOracle ro(sizeof(block));
            ro.Update(sent.data(),sent.size()); ro.Update(received.data(),received.size());
            ro.Update(choices.data(),choices.sizeBytes());
            block digest;ro.Final(digest);
            std::cout<<"audit "<<round<<" "<<digest<<"\\n";
        }
'''+a)

