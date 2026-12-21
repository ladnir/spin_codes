                if(epoch_test::rxOuter) {
                    const auto v=mSpin->reverseView();
                    for(u64 pos=0;pos<mRequestNumOts;pos+=epoch_test::rxOuter) {
                        const auto n=std::min<u64>(epoch_test::rxOuter,mRequestNumOts-pos);
                        mSpin->encoder().outputTile(v,r,pos,n);
                        hashReceiverStreaming(mAesFixedKey,r,m+pos,choices,n,pos);
                    }
                } else
