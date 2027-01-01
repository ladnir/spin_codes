#pragma once
#include "phase.h"
namespace raw {
using LayoutKernel=void(const Rec*,V*,const V*,const U*,Rec*,const Tw*,long);

template<int M,int Q,int Stride,int Slab,int Scale,
         LayoutKernel* A,LayoutKernel* B,LayoutKernel* C,LayoutKernel* D,
         decltype(drive_emit)* Finish,Hand* Scan>
struct Layout {
    static constexpr int scratch_records=4*Slab*(256/M);
    static constexpr int col(int b){return b/Q*Stride+b%Q;}
    // Pack route offsets once, outside the measured encode.
    static void pack(const uint16_t* route,uint16_t* dst){
        for(int i=0;i<2097152;i++){
            int p=route[i];
            dst[i]=(64*col(p/4)+16*(p&3))/Scale;
        }
    }
    template<bool side>
    static HOT void produce(const Rec* in,V* w,const U* key,Rec* dst,const Tw* t){
        constexpr auto top=side?drive_fft128:drive_fft0;
        constexpr auto f=side?C:A;
        constexpr auto r=side?D:B;
        top(in,w);
        for(int b=0;b<1022;b+=2){
            f(in+1024*(b+1),w,w,key+1024*b,dst+4*col(b),t,64*(col(b+1)-col(b)));
            r(in+1024*(b+2),w,w,key+1024*(b+1),dst+4*col(b+1),t,64*(col(b+2)-col(b+1)));
        }
        Finish(w,key+1024*1022,dst+4*col(1022),64*Slab*(8/M),t);
        top(in+1024*1023,w);
        Finish(w,key+1024*1023,dst+4*col(1023),64*Slab*(8/M),t);
    }
    static constexpr auto scan=Scan;
    static constexpr int next=4*(M==1?Slab:Q);
};
}
