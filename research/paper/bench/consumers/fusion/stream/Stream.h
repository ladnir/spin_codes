#pragma once
// Benchmark only. Synchronous producer and sink, with no state crossing a suspension.
#include "libOTe/Tools/Pprf/StationaryPprf.h"
#include "libOTe/Tools/Spin/SpinCode.h"

namespace osuCrypto::epoch_test {
extern "C" void bench_reverse_forward_input(const void*, const std::uint64_t*, size_t,
    void*, const std::uint32_t*, void*, std::uint64_t);

// Set once by the single-pair benchmark before the first batch.
inline unsigned treesPerTile = 0;
inline bool reference = false;

inline void reverseEpochs(span<block> x) {
    if (x.size()%64) throw RTE_LOC;
    for (size_t j=0; j<x.size()/128; ++j)
        std::swap_ranges(x.begin()+64*j, x.begin()+64*(j+1), x.end()-64*(j+1));
}

class ReverseSink {
    spin::PreparedEncoder::ReverseView view;
    alignas(64) std::byte carry[6*64]{};
    size_t left;
    unsigned region=63;
public:
    explicit ReverseSink(SpinCode& code) : view(code.reverseView()), left(view.epochs) {}

    void consume(const block* data, size_t epochs) {
        if (epochs>left) throw RTE_LOC;
        while (epochs) {
            const auto stop=view.epochs*region/64;
            const auto n=std::min(epochs,left-stop);
            bench_reverse_forward_input(data, view.rows+9*(left-1), n, view.scratch,
                view.routes+16*(left-1), carry, (view.mask>>region)&1);
            data+=n*64;
            epochs-=n;
            left-=n;
            if (left==stop && region) --region;
        }
    }
    void close() const {
        if (left) throw RTE_LOC;
        _mm_sfence();
    }
};

// Keep a tail of at most 63 blocks in the existing expansion allocation.
// Tree corrections happen in producer coordinates before handing off a tile.
template<bool Receiver, class Sink, class Correct>
OC_NOINLINE void produce(Sink& sink, u64 counter, const block* share,
    span<block> tile, size_t trees, size_t width, Correct correct) {
    const size_t batch=treesPerTile;
    if (!batch || !trees || !width || trees>tile.size()/width || tile.size()%64)
        throw RTE_LOC;
    AES aes(mAesFixedKey.hashBlock(
        block(24152452152341234,213423421546325324)^block(counter)));
    pprfVaes::YmmKey y(aes);
    pprfVaes::ZmmKey z(aes);
    size_t used=0;
    for (size_t start=0; start<trees; start+=batch) {
        const size_t end=std::min(start+batch,trees);
        for (size_t j=start; j<end; ++j) {
            auto* dst=tile.data()+used;
            const auto sum=pprf::stationaryTreeLeaves<false,Receiver,true>(
                aes,y,z,share+j*width,dst,width);
            correct(j,dst,sum);
            used+=width;
        }
        if (end==trees) {
            const auto pad=tile.size()-trees*width;
            std::fill_n(tile.data()+used,pad,ZeroBlock);
            used+=pad;
        }
        sink.consume(tile.data(),used/64);
        const auto tail=used%64;
        if (tail) std::memmove(tile.data(),tile.data()+used-tail,tail*sizeof(block));
        used=tail;
    }
    sink.close();
}

template<class Generator, class Values>
OC_NOINLINE void sender(Generator& g, SpinCode& code, span<block> buf, size_t width,
                       const Values& values, std::vector<u8>& corrections) {
    if (g.mShare.size()!=values.size()*width) throw RTE_LOC;
    ReverseSink sink(code);
    produce<false>(sink,g.mExpandCounter++,g.mShare.data(),buf,values.size(),width,
        [&](size_t j,block*,block sum){
            const block msg=sum^values[j];
            std::memcpy(corrections.data()+j*sizeof(block),&msg,sizeof(block));
        });
}

template<class Generator, class Values>
OC_NOINLINE void receiver(Generator& g, SpinCode& code, span<block> buf, size_t width,
        const Values& a, BitVector& c, const std::vector<u8>& corrections) {
    auto points=g.getPoints(PprfOutputFormat::ByTreeIndex);
    if (points.size()!=a.size() || c.size()!=a.size() || g.mShare.size()!=a.size()*width)
        throw RTE_LOC;
    ReverseSink sink(code);
    produce<true>(sink,g.mExpandCounter++,g.mShare.data(),buf,a.size(),width,
        [&](size_t j,block* tree,block sum){
            auto& p=tree[points[j]];
            block msg;
            std::memcpy(&msg,corrections.data()+j*sizeof(block),sizeof(block));
            p=((p^sum^msg^a[j])&(AllOneBlock^OneBlock)) | block(c[j]);
        });
}
}

