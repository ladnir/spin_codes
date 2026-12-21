            std::vector<u8> msg(mNumPartitions*16);
            SpinCode::prepare(mSpin,mRequestNumOts,mCodeSeed,mNoiseDist);
            mA.resize(mNoiseVecSize);
            auto& g=std::get<1>(mGenVar);
            if(g.mShare.size()!=mNumPartitions*mSizePer || g.mShare.size()>mNoiseVecSize) throw RTE_LOC;
            auto pipe=std::make_unique<epoch_test::Tiles>(*mSpin,g.mExpandCounter++);
            const auto pts=g.getPoints(PprfOutputFormat::ByTreeIndex);
            if(pts.size()!=mNumPartitions || mBaseC.size()!=pts.size()) throw RTE_LOC;
            u64 received=0;
            for(u64 i=0;i<mNumPartitions;i+=epoch_test::treesPerTile) {
                const auto end=std::min<u64>(i+epoch_test::treesPerTile,mNumPartitions);
                pipe->generate<true>(g.mShare.data(),mA,mSizePer,i,end,
                    [&](size_t j,block* tree,block sum){tree[pts[j]]^=sum^mBaseA[j];});
                while(received<end) {
                    const auto next=std::min<u64>(received+epoch_test::messageTrees,mNumPartitions);
                    span<u8> piece(msg.data()+16*received,16*(next-received));
                    co_await chl.recv(piece);
                    if(!received) setTimePoint("receiver.first");
                    received=next;
                }
                pipe->correct(mA,mSizePer,i,end,pts,mBaseC,msg.data());
                pipe->commit(mA,(end-i)*mSizePer,end==mNumPartitions?mNoiseVecSize-g.mShare.size():0);
            }
            if(received!=mNumPartitions) throw RTE_LOC;
            pipe->finish();
            setTimePoint("recver.expand.pprf");
            setTimePoint("recver.expand.bitPacking");

