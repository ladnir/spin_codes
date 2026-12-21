#pragma once
#include "Stream.h"
namespace osuCrypto::epoch_test {
inline unsigned messageTrees=0;
inline bool buffered=false;

// Every queued frame owns its part of one shared, bounded batch allocation.
// Each correction slot is written once. No data are reused before flush().
struct Frame {
    using value_type=u8;
    using size_type=size_t;
    std::shared_ptr<u8[]> owner;
    size_t offset, length;
    u8* data() {return owner.get()+offset;}
    size_t size() const {return length;}
};

// Tile boundaries do not depend on message boundaries. A partially filled
// epoch is carried into the next tile, including across socket suspensions.
class Tiles {
    ReverseSink sink;
    AES aes;
    pprfVaes::YmmKey y;
    pprfVaes::ZmmKey z;
    size_t used=0;
public:
    Tiles(SpinCode& code,u64 counter):sink(code),
        aes(mAesFixedKey.hashBlock(block(24152452152341234,213423421546325324)^block(counter))),
        y(aes),z(aes) {}

    template<bool Receiver,class Correct>
    OC_NOINLINE void generate(const block* share,span<block> buf,size_t width,size_t first,
                             size_t end,Correct correct) {
        if(!width || end<=first || end-first>(buf.size()-used)/width) throw RTE_LOC;
        auto dst=buf.data()+used;
        for(size_t j=first;j<end;++j,dst+=width) {
            auto sum=pprf::stationaryTreeLeaves<false,Receiver,true>(aes,y,z,share+j*width,dst,width);
            correct(j,dst,sum);
        }
    }
    template<class Points>
    OC_NOINLINE void correct(span<block> buf,size_t width,size_t first,size_t end,
                             const Points& pts,BitVector& c,const u8* msg) {
        auto tree=buf.data()+used;
        for(size_t j=first;j<end;++j,tree+=width) {
            auto& p=tree[pts[j]];
            block x;
            std::memcpy(&x,msg+16*j,16);
            p=((p^x)&(AllOneBlock^OneBlock)) | block(c[j]);
        }
    }
    OC_NOINLINE void commit(span<block> buf,size_t count,size_t padding) {
        used+=count;
        if(padding) std::fill_n(buf.data()+used,padding,ZeroBlock);
        used+=padding;
        sink.consume(buf.data(),used/64);
        const size_t tail=used%64;
        if(tail) std::memmove(buf.data(),buf.data()+used-tail,tail*sizeof(block));
        used=tail;
    }
    void finish() const {
        if(used) throw RTE_LOC;
        sink.close();
    }
};
}

