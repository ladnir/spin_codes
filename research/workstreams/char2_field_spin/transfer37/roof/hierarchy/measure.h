// Each call times a full pass. Raw ns, cycles and event counts are retained.
#include "counters.h"
static constexpr E groups[][3]={
    {sets[6][0],sets[6][1],sets[6][2]},
    {sets[0][0],sets[0][1],sets[0][2]},
    {{"L2_pf_command",0x460},{"L2_DC",0xf864},{"all_fills",0xff44}},
    {sets[4][0],sets[4][1],sets[3][0]},
    {sets[1][0],sets[1][1],sets[3][1]},
    {sets[2][0],sets[2][1],sets[2][2]}
};
template<class F> static void measure(const char* name,size_t bytes,size_t units,int g,int reps,F f){
    Counters cnt(groups[g]);
    for(int r=-2;r<reps;++r){
        auto a=cnt.get();
        auto t=Clock::now();
        f();
        _mm_sfence();
        auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();
        auto b=cnt.get();
        if(b.on-a.on!=b.run-a.run||ns<=0||b.v[0]<=a.v[0])std::abort();
        if(r>=0)printf("%s %zu %zu %d %d %ld %lu %lu %lu %lu\n",
           name,bytes,units,g,r,long(ns),b.v[0]-a.v[0],b.v[1]-a.v[1],b.v[2]-a.v[2],b.v[3]-a.v[3]);
    }
}
