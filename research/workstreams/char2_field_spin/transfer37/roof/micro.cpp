#include <cstdlib>
#include <chrono>
#include <cstdio>
#include <cstdint>
#include <cstddef>
using u64=std::uint64_t;
#include "counters.h"
alignas(64) unsigned char mem[16384];
constexpr E events[]={{"instr",0xc0},{"ops",0xc1},{"branches",0xc2}};
void trial(const char *name,void(*f)(size_t,void*),size_t per){
    auto it=2000000/per;
    f(500,mem); Counters c(events);
    for(int i=0;i<7;i++){
        auto a=c.get();auto t=std::chrono::steady_clock::now();
        f(it,mem);
        auto dt=(std::chrono::steady_clock::now()-t).count();auto b=c.get();
        if(b.on-a.on!=b.run-a.run)std::abort();
        printf("%s,%d,%zu,%zu,%ld,%lu,%lu,%lu\n",name,i,per,it,dt,b.v[0]-a.v[0],b.v[1]-a.v[1],b.v[2]-a.v[2]);
    }
}
#include "micro.h"
int main(){for(int i=0;i<16384;i++)mem[i]=(i*47)%251;run();}
