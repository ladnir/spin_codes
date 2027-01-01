#pragma once
#include "refresh.h"
namespace raw {
extern "C" TileBatch quick_0,quick_1;
template<bool side,TileBatch* batch>
HOT void produce_quick(const Rec* in,V* w,const U* key,Rec* dst,const Tw* t){
    constexpr auto top=side?drive_fft128:drive_fft0;

    top(in,w);
    for(int b=0;b<1024;b+=128){
        const long shift=64*((3*(b/128))&7);
        int stop=std::min(b+128,1022);
        batch(in+1024*(b+1),w,w,key+1024*b,dst+32*b,t,shift,in+1024*(stop+1));
    }
    rot_end(w,key+1024*1022,dst+32*1022,524288,t);
    top(in+1024*1023,w);
    rot_end(w,key+1024*1023,dst+32*1023,524288,t);
}
inline void encode_quick(const Rotated16& layout,const Rec* in,Rec* scratch,Rec* out){
    const auto& p=layout.plan;
    alignas(64) V workspace[256],carry[16]{};
    for(int side=0;side<2;++side){
        int off=side*1048576;
        if(side)produce_quick<true,quick_1>(in,workspace,p.producer+off,scratch,p.w+32);
        else produce_quick<false,quick_0>(in,workspace,p.producer,scratch,p.w);
        refresh_scan(scratch,out+off,p.refresh+off,p.index+off,4096,
                 &p.H[0][0][0],carry,scratch+4);
    }
    _mm_sfence();
}
}
