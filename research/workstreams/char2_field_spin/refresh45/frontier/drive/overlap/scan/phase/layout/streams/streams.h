#pragma once
#include "rotated.h"
namespace raw {
template<Rotating* A,Rotating* B,Rotating* C,Rotating* D,Hand* Scan,
         int Pitch,int Group,bool Diagnostic,bool NT,decltype(drive_emit)* Last=rot_end,bool Wide=false,int Skew=0>
struct Streams {
    static void setup(const uint16_t* base,void* ext){
        if constexpr(Skew){
            for(int i=0;i<2097152;i++){
                int x=base[i],k=(i/131072)%8;
                reinterpret_cast<uint16_t*>(ext)[i]=(x&~8191)|((x+64*k*Skew)&8191);
            }
        }
        if constexpr(Wide){
            for(int i=0;i<2097152;i++){
                int x=base[i], slab=(i/32768)%32;
                static_cast<uint32_t*>(ext)[i]=((slab/Group)*Group*1024+Group*(x/64)+slab%Group)*64+x%64;
            }
        }
    }
    static HOT const uint16_t* index(const uint16_t* base,void* ext,int off){
        if constexpr(Wide)return reinterpret_cast<const uint16_t*>(static_cast<uint32_t*>(ext)+off);
        else if constexpr(Skew)return reinterpret_cast<uint16_t*>(ext)+off;
        else return base+off;
    }
    static constexpr auto scan=Scan;
    static constexpr bool diagnostic=Diagnostic;
    template<bool side>
    static HOT void produce(const Rec* in,V* w,const U* key,Rec* dst,const Tw* t){
        constexpr auto top=side?drive_fft128:drive_fft0;
        constexpr auto forward=side?C:A;
        constexpr auto reverse=side?D:B;
        top(in,w);
        auto delta=[](int b){if constexpr(Skew)return (long((b%128)/Skew+9-128/Skew)<<32);else return 0L;};
        for(int start=0;start<1024;start+=128){
            const long shift=64*((3*(start/128))&7);
            for(int b=start;b<std::min(1022,start+128);b+=2){
                forward(in+1024*(b+1),w,w,key+1024*b,dst+32*b*Group,t,shift+delta(b));
                reverse(in+1024*(b+2),w,w,key+1024*(b+1),dst+32*(b+1)*Group,t,shift+delta(b+1));
            }
        }
        if(NT)_mm_sfence();
        Last(w,key+1024*1022,dst+32*1022*(Wide?Group:1),Pitch,t);
        top(in+1024*1023,w);
        Last(w,key+1024*1023,dst+32*1023*(Wide?Group:1),Pitch,t);
    }
};
using Original=Streams<rot_v0_0,rot_v0_0r,rot_v0_1,rot_v0_1r,rot_scan,524288,1,false,false>;
// Each call owns all 32 output streams over a run of tiles with
// constant rotation, alternating the two workspace orientations.
using Batch=void(const Rec*,V*,const V*,const U*,Rec*,const Tw*,long,const Rec*);
template<Batch* A,Batch* B>
struct Batches:Original {
    template<bool side>
    static HOT void produce(const Rec* in,V* w,const U* key,Rec* dst,const Tw* t){
        constexpr auto top=side?drive_fft128:drive_fft0;
        constexpr auto batch=side?B:A;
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
};
}
