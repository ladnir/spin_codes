            auto msg=std::make_shared_for_overwrite<u8[]>(16*mNumPartitions);
            mB.resize(mNoiseVecSize);
            (void)prng.get<block>();
            auto& g=std::get<1>(mGenVar);
            if(g.mShare.size()!=mNumPartitions*mSizePer || g.mShare.size()>mNoiseVecSize) throw RTE_LOC;
            const auto counter=g.mExpandCounter++;
            const u64 lead=std::min<u64>(mNumPartitions,epoch_test::txLead);
            u64 sent=0;
            while(sent<lead) {
                const auto next=std::min<u64>(sent+epoch_test::messageTrees,mNumPartitions);
                if(next>lead) throw RTE_LOC;
                epoch_test::expandPrefix<false>(counter,g.mShare.data(),mB,mSizePer,sent,next,
                    [&](size_t j,block sum){
                        const auto x=sum^delta[j];
                        std::memcpy(msg.get()+16*j,&x,16);
                    });
                if(!sent) setTimePoint("sender.first");
                epoch_test::Frame frame{msg,16*sent,16*(next-sent)};
                co_await chl.send(std::move(frame));
                sent=next;
            }
            SpinCode::prepare(mSpin,mRequestNumOts,mCodeSeed,mNoiseDist);
            auto pipe=std::make_unique<epoch_test::Tiles>(*mSpin,counter);
            if(lead) pipe->commitPrefix(mB,0,lead*mSizePer,true,
                lead==mNumPartitions?mNoiseVecSize-g.mShare.size():0);
            for(u64 i=lead;i<mNumPartitions;i+=epoch_test::treesPerTile) {
                const auto end=std::min<u64>(i+epoch_test::treesPerTile,mNumPartitions);
                pipe->generate<false>(g.mShare.data(),mB,mSizePer,i,end,
                    [&](size_t j,block*,block sum){
                        const auto x=sum^delta[j];
                        std::memcpy(msg.get()+16*j,&x,16);
                    });
                while(sent<end) {
                    const auto next=std::min<u64>(sent+epoch_test::messageTrees,mNumPartitions);
                    if(next>end) break;
                    if(!sent) setTimePoint("sender.first");
                    if(epoch_test::buffered) {
                        epoch_test::Frame frame{msg,16*sent,16*(next-sent)};
                        co_await chl.send(std::move(frame));
                    } else {
                        span<u8> piece(msg.get()+16*sent,16*(next-sent));
                        co_await chl.send(piece);
                    }
                    sent=next;
                }
                pipe->commit(mB,(end-i)*mSizePer,end==mNumPartitions?mNoiseVecSize-g.mShare.size():0);
            }
            if(sent!=mNumPartitions) throw RTE_LOC;
            pipe->finish();
            setTimePoint("sender.expand.pprf");

