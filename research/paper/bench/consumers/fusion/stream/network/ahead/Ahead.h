#pragma once
#include "Tiles.h"

namespace osuCrypto::epoch_test {
// Local scheduling controls only. The number of trees per wire frame is fixed
// by messageTrees, even when a frame straddles the staged prefix.
inline unsigned txLead=0, rxLead=0;
inline bool cacheLead=false;
inline unsigned txOuter=0,rxOuter=0;

// Keep SIMD objects on an ordinary stack. The caller owns buf and msg across
// any later socket suspensions. The seed counter advances only once per batch.
template<bool Receiver, class Correct>
OC_NOINLINE void expandPrefix(u64 counter,const block* share,span<block> buf,
                              size_t width,size_t first,size_t end,Correct correct) {
    if(!width || end<=first || end>buf.size()/width) throw RTE_LOC;
    AES aes(mAesFixedKey.hashBlock(block(24152452152341234,213423421546325324)^block(counter)));
    const pprfVaes::YmmKey y(aes);
    const pprfVaes::ZmmKey z(aes);
    for(size_t j=first;j<end;++j) {
        auto dst=buf.data()+j*width;
        auto src=share+j*width;
        const auto sum=(!cacheLead && !(reinterpret_cast<std::uintptr_t>(dst)&63))
            ? pprf::stationaryTreeLeaves<true,Receiver,true>(aes,y,z,src,dst,width)
            : pprf::stationaryTreeLeaves<false,Receiver,true>(aes,y,z,src,dst,width);
        correct(j,sum);
    }
    if(!cacheLead) _mm_mfence();
}

// Correct in tree coordinates. The low bit travels with the corrected leaf.
// The complete prefix uses the expansion buffer in order, without tile copies.
template<class Points>
OC_NOINLINE void applyPrefix(span<block> buf,size_t width,size_t first,size_t end,
                             const Points& points,BitVector& choices,const block* offsets,const u8* msg) {
    for(size_t j=first;j<end;++j) {
        auto& p=buf[j*width+points[j]];
        block x;
        std::memcpy(&x,msg+16*j,16);
        p=((p^x^offsets[j])&(AllOneBlock^OneBlock))|block(choices[j]);
    }
}
}
