// Sequential reference with the same total useful bytes as two materialized stages.
// No arithmetic, route, scatter or key expansion. Timed as a service reference only.
#include <cstdint>
#include <cstddef>
#include <cstdlib>
#include <cstdio>
#include <chrono>
#include <cstring>
#include <immintrin.h>
using u64=std::uint64_t;
#include "counters.h"
using Clock=std::chrono::steady_clock;
__attribute__((noinline)) void stream(char* dst,const char* src,size_t reads){
    // write 8 lines per round and read either 5+1/8 or 9+1/4 lines on average
    // by interleaving one read-only sweep with a fixed-size output sweep.
    auto end=src+reads;
    for(int i=0;i<65536;i++){
        auto stop=src+(reads/64*(i+1)/65536-reads/64*i/65536)*64;
        for(;src!=stop;src+=64)asm volatile("vmovdqa64 (%0), %%zmm1"::"r"(src):"zmm1","memory");
        for(int j=0;j<8;j++)_mm512_stream_si512((__m512i*)(dst+64*j),_mm512_set1_epi64(123));
        dst+=512;
    }
    if(src!=end)std::abort();
    _mm_sfence();
}
int main(){
    constexpr size_t m=1<<20;
    auto buf=(char*)std::aligned_alloc(64,160*m);
    if(!buf)return 1;
    memset(buf,0x73,160*m);
    Counters cnt(sets[6]);
    for(int r=-4;r<41;r++){
        auto a=cnt.get();
        auto t=Clock::now();
        stream(buf+64*m,buf,20*m+m/2);
        auto b=cnt.get();
        stream(buf+112*m,buf+64*m,37*m);
        auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();
        auto c=cnt.get();
        if(c.on-a.on!=c.run-a.run)std::abort();
        if(r>=0)printf("%d,%ld,%lu,%lu,%lu,%lu\n",r,long(ns),b.v[0]-a.v[0],c.v[0]-b.v[0],b.v[1]-a.v[1],c.v[1]-b.v[1]);
    }
    std::free(buf);
}
