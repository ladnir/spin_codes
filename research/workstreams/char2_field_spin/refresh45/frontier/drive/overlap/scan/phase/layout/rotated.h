#pragma once
#include "phase.h"

namespace raw {
extern "C" {
    using Rotating=void(const Rec*,V*,const V*,const U*,Rec*,const Tw*,long);
    Rotating rot_v0_0,rot_v0_0r,rot_v0_1,rot_v0_1r;
    decltype(drive_emit) rot_end;
    Hand rot_scan;
}

// Same caller-owned arrays as Packed16. The packed offsets refer to
// rotated lines and must stay paired with the rotated producer and scan.
struct Rotated16 {
    Packed16 plan;
    Rotated16(const Tables& t,const U* outer,const U* d1,const U* d2,
              const uint16_t* route,U* a,U* b,uint16_t* index)
        :plan(4096,t,outer,d1,d2,route,a,b,index){
        for(int i=0;i<2097152;i++){
            // Raw offset = 64*block + 2*lane, in units of eight bytes.
            // Bits 3..5 select one of the eight consecutive cache lines.
            int stripe=index[i]>>13;
            index[i]|=8*((i/4096+3*stripe)&7);
        }
    }
};

template<bool side>
HOT void rotated_producer(const Rec* in,V* w,const U* key,Rec* dst,const Tw* t){
    constexpr auto top=side?drive_fft128:drive_fft0;
    constexpr auto forward=side?rot_v0_1:rot_v0_0;
    constexpr auto reverse=side?rot_v0_1r:rot_v0_0r;
    top(in,w);
    for(int start=0;start<1024;start+=128){
        const long shift=64*((3*(start/128))&7);
        for(int b=start;b<std::min(1022,start+128);b+=2){
            forward(in+1024*(b+1),w,w,key+1024*b,dst+32*b,t,shift);
            reverse(in+1024*(b+2),w,w,key+1024*(b+1),dst+32*(b+1),t,shift);
        }
    }
    // Blocks 1022 and 1023 both use rotation 5, baked into rot_end.
    rot_end(w,key+1024*1022,dst+32*1022,524288,t);
    top(in+1024*1023,w);
    rot_end(w,key+1024*1023,dst+32*1023,524288,t);
}

inline void encode_rotated(const Rotated16& layout,const Rec* in,Rec* scratch,Rec* out){
    const auto& p=layout.plan;
    alignas(64) V workspace[256],carry[16]{};
    for(int side=0;side<2;++side){
        int off=side*1048576;
        if(side)rotated_producer<true>(in,workspace,p.producer+off,scratch,p.w+32);
        else rotated_producer<false>(in,workspace,p.producer,scratch,p.w);
        rot_scan(scratch,out+off,p.refresh+off,p.index+off,4096,
                 &p.H[0][0][0],carry,scratch+4);
    }
    _mm_sfence();
}
}
