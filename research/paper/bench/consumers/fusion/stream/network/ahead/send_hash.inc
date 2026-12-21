            if(epoch_test::txOuter) {
                if(!streamingStores) throw RTE_LOC;
                const auto v=mSpin->reverseView();
                auto deliver=[&]<bool aligned>() {
                    for(u64 i=0;i<mRequestNumOts;i+=epoch_test::txOuter) {
                        const auto n=std::min<u64>(epoch_test::txOuter,mRequestNumOts-i);
                        mSpin->encoder().outputTile(v,mB.data(),i,n);
                        hashSenderVaes<true,aligned>(mAesFixedKey,mB.data(),messages.data()+i,n,*mDelta);
                    }
                };
                if(reinterpret_cast<std::uintptr_t>(messages.data())%32)
                    deliver.template operator()<false>();
                else deliver.template operator()<true>();
                _mm_sfence();
                setTimePoint("sender.expand.hash");
                return;
            }
