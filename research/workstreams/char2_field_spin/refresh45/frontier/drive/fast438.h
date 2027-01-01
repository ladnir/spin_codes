#pragma once
#include "packed16.h"
namespace raw {
static_assert(O==512 && W==128);
extern "C" {
    decltype(fft0) drive_fft0,drive_fft128;
    decltype(emit8) drive_emit;
    Hand drive_scan;
}

// Reuse the existing validated 4096-group plan and exact buffer sizes.
// Keep in, scratch and out disjoint and aligned to 64 bytes.
inline void encode438(const Packed16& p,const Rec* in,Rec* scratch,Rec* out){
    if(p.R!=4096)throw std::invalid_argument("encode438 expects K=2^20");
    constexpr int R=4096;
    alignas(64) V workspace[256];
    alignas(64) V carry[16]{};
    for(int side=0;side<2;++side){
        for(int g=0;g<R;g+=4){
            if(side)drive_fft128(in+256*g,workspace);
            else drive_fft0(in+256*g,workspace);
            drive_emit(workspace,p.producer+256*(side*R+g),scratch+8*g,128*R,p.w+32*side);
        }
        int off=side*256*R;
        drive_scan(scratch,out+off,p.refresh+off,p.index+off,R,
                   &p.H[0][0][0],carry,scratch+4);
    }
    _mm_sfence();
}
}
