            auto msg=std::make_shared_for_overwrite<u8[]>(16*mNumPartitions);
            SpinCode::prepare(mSpin,mRequestNumOts,mCodeSeed,mNoiseDist);
            mB.resize(mNoiseVecSize);
            (void)prng.get<block>();
            auto& g=std::get<1>(mGenVar);
            if(g.mShare.size()!=mNumPartitions*mSizePer || g.mShare.size()>mNoiseVecSize) throw RTE_LOC;
            auto pipe=std::make_unique<epoch_test::Tiles>(*mSpin,g.mExpandCounter++);
            u64 sent=0;
            for(u64 i=0;i<mNumPartitions;i+=epoch_test::treesPerTile) {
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

