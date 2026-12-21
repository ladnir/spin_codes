// One paired benchmark. Both endpoints run on their own pinned executor.
    if(cmd.isSet("wall")) {
        require(paired && !regular && receiverCpu==7 && !epoch_test::reference);
        macoro::thread_pool txPool,rxPool;
        auto wt=txPool.make_work(),wr=rxPool.make_work();
        pin(15); txPool.create_thread();
        pin(7); rxPool.create_thread();
        pin(15);
        auto pair=cp::LocalAsyncSocket::makePair();
        pair[0].setExecutor(txPool);
        pair[1].setExecutor(rxPool);
        // Closures and every referenced object live until both tasks finish.
        auto tx=[&]() -> macoro::task<> {
            co_await txPool.schedule();
            require(sched_getcpu()==15);
            co_await s.silentSendInplace(delta,k,ps,pair[0]);
            require(sched_getcpu()==15);
            s.hash(sent,ChoiceBitPacking::True,streaming);
        };
        auto rx=[&]() -> macoro::task<> {
            co_await rxPool.schedule();
            require(sched_getcpu()==7);
            co_await r.silentReceiveInplace(k,pr,pair[1],ChoiceBitPacking::True);
            require(sched_getcpu()==7);
            r.hash(choices,received,ChoiceBitPacking::True);
        };
        for(unsigned round=0;round<trials+5;++round) {
            base(s,r,bases,delta);
            const auto seed=s.mCodeSeed;
            const auto ctr=sg->mExpandCounter;
            st.reset(); rt.reset();
            const auto begin=Clock::now();
            auto done=macoro::sync_wait(macoro::when_all_ready(tx(),rx()));
            const auto end=Clock::now();
            std::get<0>(done).result();
            std::get<1>(done).result();
            require(s.mCodeSeed==r.mCodeSeed && s.mCodeSeed==mAesFixedKey.hashBlock(seed));
            require(sg->mExpandCounter==ctr+1 && rg->mExpandCounter==ctr+1);
            require(ss==sg->mShare.data() && rs==rg->mShare.data());
            pin(7);
            for(size_t i=0;i<k;++i) require(received[i]==sent[i][choices[i]]);
            pin(15);
            if(round>=5) std::cout<<"wall "<<ms(begin,end)<<" "
                <<stage(st,"sender.expand.start","sender.expand.pprf")<<" "
                <<stage(rt,"recver.expand.start","recver.expand.pprf")<<"\n";
        }
        std::cout<<"verified\n";
        return 0;
    }
