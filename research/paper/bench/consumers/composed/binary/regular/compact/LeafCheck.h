// Exercise every even compact width in small trees, including an odd number
// of rows with an extra live lane. Compare against the original full hashes.
static void checkLeaves() {
    PRNG rng(block(87,44));
    CoeffCtxGF2 ctx;
    const auto keep=AllOneBlock^OneBlock;
    u64 checked=0;
    for(u64 rows=1;rows<=256;rows*=2) {
        std::vector<AlignedArray<block,8>> parents(rows);
        for(auto& row:parents) rng.get(row.data(),8);
        std::vector<block> raw(16*rows),dst(16*rows+2);
        auto sums=pprfVaes::fullLeafLevel<false>(parents,raw.data());
        for(u64 width=8*rows+2;width<16*rows;width+=2) {
            const block guard=block(45,87);
            dst[0]=dst[width+1]=guard;
            for(bool clear:{false,true}) {
                std::array<block,2> got{OneBlock,AllOneBlock};
                const auto count=clear ?
                    pprf::hashPhysicalBlockLeaves<false,true,true>(parents,width,dst.data()+1,got,ctx) :
                    pprf::hashPhysicalBlockLeaves<true,false,true>(parents,width,dst.data()+1,got,ctx);
                require(count==width && dst[0]==guard && dst[width+1]==guard);
                require(got[0]==(sums[0]^OneBlock) && got[1]==(sums[1]^AllOneBlock));
                u64 n=0;
                for(u64 row=0;row<2*rows;++row)
                    for(u64 lane=0;lane<8;++lane)
                        if(lane*(2*rows)+row<width)
                            require(dst[1+n++]==(raw[8*row+lane]&(clear?keep:AllOneBlock)));
                require(n==width);
            }
            ++checked;
        }
    }
    std::cout<<"leaf-checks "<<checked<<std::endl;
}
