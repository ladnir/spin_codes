#pragma once
#include "inner.h"
namespace raw {
extern "C" {
    Mixed phase0,phase0r,phase1,phase1r;
    Hand spread438;
}
// Both workspace arguments to a phase kernel must point at the same tile.
// It first drains a column of the preceding tile, then fills exactly those
// positions while the terminal stage reads the next column.
template<bool second>
HOT void phase_producer(const Rec* in,V* w,const U* key,Rec* dst,const Tw* t){
    constexpr auto top=second?drive_fft128:drive_fft0;
    constexpr auto forward=second?phase1:phase0;
    constexpr auto reverse=second?phase1r:phase0r;
    top(in,w);
    for(int g=4;g<4092;g+=8){
        forward(in+256*g,w,w,key+256*(g-4),dst+8*(g-4),t);
        reverse(in+256*(g+4),w,w,key+256*g,dst+8*g,t);
    }
    drive_emit(w,key+256*4088,dst+8*4088,524288,t);
    top(in+256*4092,w);
    drive_emit(w,key+256*4092,dst+8*4092,524288,t);
}

inline void encode_phase(const Packed16& p,const Rec* in,Rec* scratch,Rec* out){
    if(p.R!=4096)throw std::invalid_argument("encode_phase expects K=2^20");
    alignas(64) V workspace[256],carry[16]{};
    for(int side=0;side<2;++side){
        int off=side*1048576;
        if(side)phase_producer<true>(in,workspace,p.producer+off,scratch,p.w+32);
        else phase_producer<false>(in,workspace,p.producer,scratch,p.w);
        spread438(scratch,out+off,p.refresh+off,p.index+off,4096,
                   &p.H[0][0][0],carry,scratch+4);
    }
    _mm_sfence();
}
}
