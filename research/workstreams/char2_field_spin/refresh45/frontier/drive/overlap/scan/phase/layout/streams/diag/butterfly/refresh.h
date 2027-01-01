#pragma once
#include "diag.h"
namespace raw {
extern "C" Hand refresh_scan;
inline void encode_refresh(const Rotated16& layout,const Rec* in,Rec* scratch,Rec* out){
    const auto& p=layout.plan;
    alignas(64) V workspace[256],carry[16]{};
    for(int side=0;side<2;++side){
        int off=side*1048576;
        if(side)batch_producer<true>(in,workspace,p.producer+off,scratch,p.w+32);
        else batch_producer<false>(in,workspace,p.producer,scratch,p.w);
        refresh_scan(scratch,out+off,p.refresh+off,p.index+off,4096,
                 &p.H[0][0][0],carry,scratch+4);
    }
    _mm_sfence();
}
}
