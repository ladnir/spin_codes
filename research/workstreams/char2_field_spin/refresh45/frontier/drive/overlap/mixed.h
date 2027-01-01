#pragma once
#include "fast438.h"
namespace raw {
extern "C" {
    using Mixed=void(const Rec*,V*,const V*,const U*,Rec*,const Tw*);
    Mixed mixed0,mixed0r,mixed1,mixed1r;
}

// Both workspace arguments to a mixed kernel must point at the same tile.
// It first drains a column of the preceding tile, then fills exactly those
// positions while the terminal stage reads the next column.
template<bool second>
HOT void mixed_producer(const Rec* in,V* w,const U* key,Rec* dst,const Tw* t){
    constexpr auto top=second?drive_fft128:drive_fft0;
    constexpr auto forward=second?mixed1:mixed0;
    constexpr auto reverse=second?mixed1r:mixed0r;
    top(in,w);
    for(int g=4;g<4092;g+=8){
        forward(in+256*g,w,w,key+256*(g-4),dst+8*(g-4),t);
        reverse(in+256*(g+4),w,w,key+256*g,dst+8*g,t);
    }
    drive_emit(w,key+256*4088,dst+8*4088,524288,t);
    top(in+256*4092,w);
    drive_emit(w,key+256*4092,dst+8*4092,524288,t);
}

inline void encode_mixed(const Packed16& p,const Rec* in,Rec* scratch,Rec* out){
    if(p.R!=4096)throw std::invalid_argument("encode_mixed expects K=2^20");
    alignas(64) V workspace[256],carry[16]{};
    for(int side=0;side<2;++side){
        int off=side*1048576;
        if(side)mixed_producer<true>(in,workspace,p.producer+off,scratch,p.w+32);
        else mixed_producer<false>(in,workspace,p.producer,scratch,p.w);
        drive_scan(scratch,out+off,p.refresh+off,p.index+off,4096,
                   &p.H[0][0][0],carry,scratch+4);
    }
    _mm_sfence();
}
}
