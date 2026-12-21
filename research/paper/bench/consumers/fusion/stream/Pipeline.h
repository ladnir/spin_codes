#pragma once
#include "Stream.h"

namespace osuCrypto::epoch_test {
// A protocol message may cover several compute tiles. Sender and receiver
// must agree on the message boundaries. Tile widths may differ.
inline unsigned messageTrees=0;

// Owned by the OT coroutine. Heap alignment covers the SIMD key and carry.
// All references passed to push() expire before the next socket operation.
class Pipeline {
    ReverseSink sink;
    AES aes;
    pprfVaes::YmmKey y;
    pprfVaes::ZmmKey z;
    size_t used=0;
public:
    Pipeline(SpinCode& code, u64 counter) : sink(code),
        aes(mAesFixedKey.hashBlock(block(24152452152341234,213423421546325324)^block(counter))),
        y(aes), z(aes) {}

    template<bool Receiver, class Correct>
    OC_NOINLINE void push(const block* share, span<block> tile, size_t width, size_t trees,
                          size_t first, size_t limit, Correct correct) {
        if(!width || trees>tile.size()/width || limit>trees || first>=limit) throw RTE_LOC;
        for(size_t start=first;start<limit;start+=treesPerTile) {
            const size_t end=std::min(start+treesPerTile,limit);
            for(size_t j=start;j<end;++j) {
                block* dst=tile.data()+used;
                block sum=pprf::stationaryTreeLeaves<false,Receiver,true>(
                    aes,y,z,share+j*width,dst,width);
                correct(j,dst,sum);
                used+=width;
            }
            if(end==trees) {
                const auto pad=tile.size()-trees*width;
                std::fill_n(tile.data()+used,pad,ZeroBlock);
                used+=pad;
            }
            sink.consume(tile.data(), used/64);
            const auto tail=used%64;
            if(tail) std::memmove(tile.data(),tile.data()+used-tail,tail*sizeof(block));
            used=tail;
        }
        if(limit==trees) sink.close();
    }
};
}
