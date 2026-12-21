// Included in the binary benchmark only. Compare raw producer output
// plus the explicit epoch permutation against the incremental implementation.
static void compareRegular(u64 k) {
    SilentOtExtSender s;
    SilentOtExtReceiver r;
    s.configure(k,2,1,SilentSecType::SemiHonest,SdNoiseDistribution::Regular,MultType::Spin);
    r.configure(k,2,1,SilentSecType::SemiHonest,SdNoiseDistribution::Regular,MultType::Spin);
    s.mSpin.emplace(k,s.mCodeSeed,s.mNoiseDist);
    r.mSpin.emplace(k,r.mCodeSeed,r.mNoiseDist);
    require(s.mSpin->encoder().setup_options().mode==spin::SetupMode::Full);
    require(s.mSpin->encoder().supports_reverse_stream());
    PRNG bases(block(21,9)),ps(block(45,81)),pr(block(14,88)),ref(block(45,81));
    auto sockets=cp::LocalAsyncSocket::makePair();
    const auto n=2*k, width=s.mSizePer, trees=s.mNumPartitions;
    const auto used=width*trees;
    std::cout<<"geometry "<<k<<" "<<trees<<" "<<width<<" "<<n-used<<std::endl;
    AlignedUnVector<block> a(used),b(used),delta(1),permuted(n);
    auto paired=[](auto tx,auto rx) {
        auto joined=macoro::sync_wait(macoro::when_all_ready(std::move(tx),std::move(rx)));
        std::get<0>(joined).result();
        std::get<1>(joined).result();
    };
    for(unsigned round=0;round<2;++round) {
        std::vector<std::array<block,2>> pairs(s.baseCount().mBaseOtCount);
        bases.get(reinterpret_cast<block*>(pairs.data()),2*pairs.size());
        auto choices=r.sampleBaseChoiceBits(bases);
        std::vector<block> selected(pairs.size());
        for(u64 j=0;j<selected.size();++j) selected[j]=pairs[j][choices[j]];
        delta[0]=bases.get<block>();
        auto install=[&] {
            s.setBaseCors(pairs,{},delta[0]);
            r.setBaseCors(selected,choices,{},{});
        };
        install();
        auto points=r.getPoints();
        paired(s.gen().expand(sockets[0],delta,ref.get<block>(),b,s.mPprfFormat,true,1,{}),
               r.gen().expand(sockets[1],a,r.mPprfFormat,true,1,{}));
        require(!s.hasBaseCors() && !r.hasBaseCors());
        for(auto& x:a) x&=AllOneBlock^OneBlock;
        for(auto p:points) a[p]|=OneBlock;
        Shares tx(k/256,true),rx(k/256,true),expectTx(k/256,true),expectRx(k/256,true);
        auto ordinary=[&](const auto& v) {
            for(u64 i=0;i<n;++i)
                permuted[n-64-64*(i/64)+i%64]=i<used?v[i]:ZeroBlock;
            s.mSpin->transpose(permuted);
            return span<block>(permuted.data(),k);
        };
        compressSender(delta[0],ordinary(b),expectTx.c,expectTx.a,expectTx.b);
        compressRecver(ordinary(a),expectRx.c,expectRx.a,expectRx.b);
        install();
        using namespace osuCrypto::spin_ot::detail;
        paired(RegularTiles::run(s,BinaryHash<true,true>{tx.out(),delta[0]},ps,sockets[0]),
               RegularTiles::run(r,BinaryHash<false,true>{rx.out(),ZeroBlock},pr,sockets[1]));
        require(!s.hasBaseCors() && !r.hasBaseCors());
        require(tx.a==expectTx.a && tx.b==expectTx.b && tx.c==expectTx.c);
        require(rx.a==expectRx.a && rx.b==expectRx.b && rx.c==expectRx.c);
    }
    std::cout<<"matched "<<k<<std::endl;
}
