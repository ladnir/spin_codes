            std::vector<u8> msg(mNumPartitions*16);
            mA.resize(mNoiseVecSize);
            auto& g=std::get<1>(mGenVar);
            if(g.mShare.size()!=mNumPartitions*mSizePer || g.mShare.size()>mNoiseVecSize) throw RTE_LOC;
            const auto counter=g.mExpandCounter++;
            const u64 lead=std::min<u64>(mNumPartitions,epoch_test::rxLead);
            const auto pts=g.getPoints(PprfOutputFormat::ByTreeIndex);
            if(pts.size()!=mNumPartitions || mBaseC.size()!=pts.size()) throw RTE_LOC;
            if(lead) epoch_test::expandPrefix<true>(counter,g.mShare.data(),mA,mSizePer,0,lead,
                [&](size_t j,block sum){mBaseA[j]^=sum;});
            SpinCode::prepare(mSpin,mRequestNumOts,mCodeSeed,mNoiseDist);
            auto pipe=std::make_unique<epoch_test::Tiles>(*mSpin,counter);
            setTimePoint("receiver.ready");
            u64 received=0;
            while(received<lead) {
                const auto next=std::min<u64>(received+epoch_test::messageTrees,mNumPartitions);
                span<u8> piece(msg.data()+16*received,16*(next-received));
                co_await chl.recv(piece);
                if(!received) setTimePoint("receiver.first");
                const auto end=std::min(next,lead);
                epoch_test::applyPrefix(mA,mSizePer,received,end,pts,mBaseC,mBaseA.data(),msg.data());
                pipe->commitPrefix(mA,received*mSizePer,end*mSizePer,end==lead,
                    end==mNumPartitions?mNoiseVecSize-g.mShare.size():0);
                received=next;
            }
            for(u64 i=lead;i<mNumPartitions;i+=epoch_test::treesPerTile) {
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

