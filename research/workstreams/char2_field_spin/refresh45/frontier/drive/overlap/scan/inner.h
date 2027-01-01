#pragma once
#include "mixed.h"
namespace raw {
extern "C" Hand stream438;
inline void encode_inner(const Packed16& p,const Rec* in,Rec* scratch,Rec* out){
    if(p.R!=4096)throw std::invalid_argument("encode_inner expects K=2^20");
    alignas(64) V workspace[256],carry[16]{};
    for(int side=0;side<2;++side){
        int off=side*1048576;
        if(side)mixed_producer<true>(in,workspace,p.producer+off,scratch,p.w+32);
        else mixed_producer<false>(in,workspace,p.producer,scratch,p.w);
        stream438(scratch,out+off,p.refresh+off,p.index+off,4096,
                   &p.H[0][0][0],carry,scratch+4);
    }
    _mm_sfence();
}
}
