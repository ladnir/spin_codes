#include <cstdint>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <immintrin.h>
using u64=std::uint64_t;
#include "counters.h"
extern "C" void parity0(const void*,void*,const u64*);
extern "C" void parity32(const void*,void*,const u64*);
extern "C" void mixAsm(const void*,void*,size_t,const uint8_t*,unsigned);
extern "C" void mixCache(const void*,void*,size_t,const uint8_t*,unsigned);
alignas(64) unsigned char x[8192],y[8192],output[16384],keys[2304];
alignas(64) u64 mats[256];
template<int k> __attribute__((noinline)) void run(){
    // 8 parity networks per prefix call. One coset, 16 pairs per mix call.
    for(int r=0;r<4096;r++){
        if constexpr(k==0)parity0(x,y,mats);
        if constexpr(k==1)parity32(x,y,mats);
        if constexpr(k==2)mixCache(y,output,64,keys,32);
        if constexpr(k==3)mixAsm(y,output,64,keys,32);
    }
    _mm_sfence();
}
template<int k> void check(Counters& cnt){
    auto a=cnt.get();run<k>();auto b=cnt.get();
    if(b.on-a.on!=b.run-a.run)std::abort();
    printf("%d,%lu,%lu,%lu,%lu\n",k,b.v[0]-a.v[0],b.v[1]-a.v[1],b.v[2]-a.v[2],b.v[3]-a.v[3]);
}
int main(){
    for(size_t i=0;i<sizeof(x);i++)x[i]=i*113+17;
    for(size_t i=0;i<sizeof(keys);i++)keys[i]=i*53+31;
    for(size_t i=0;i<256;i++)mats[i]=i*0x1276923968253ull;
    Counters cnt(sets[4]);
    run<0>();run<1>();run<2>();run<3>();
    for(int i=0;i<15;i++){
        check<0>(cnt);check<1>(cnt);check<2>(cnt);check<3>(cnt);
    }
}
