#include <cstdint>
#include <chrono>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <algorithm>
#include <immintrin.h>
#include <sys/mman.h>
using u64=std::uint64_t;
using Clock=std::chrono::steady_clock;
#include "measure.h"
#include "band.h"
constexpr size_t Mi=1<<20;
static char* mem(size_t bytes){
    char* p=(char*)std::aligned_alloc(2*Mi,bytes);
    if(!p)std::abort();
    madvise(p,bytes,MADV_HUGEPAGE);
    memset(p,0x81,bytes);
    return p;
}
template<auto fn,int lines> void micro(const char* name,char* s,char* d,size_t n,int g){
    const auto rounds=n/(64*lines), bytes=rounds*64*lines;
    const auto copies=std::max<size_t>(1,16*Mi/bytes);
    measure(name,bytes,copies*bytes,g,7,[&]{
        for(size_t i=0;i<copies;++i)fn(s,d,rounds);
    });
}
// Read 20.5 and 37 MiB, store 32 MiB each. The second stage consumes
// the previous 32 MiB plus 5 MiB. The 64 KiB hint guard is allocated.
template<auto first,auto second>
void stream(const char* name,char* s,char* d,char* out,int g){
    measure(name,121*Mi+Mi/2,Mi,g,11,[&]{
        first(s,d,8192);
        _mm_sfence();
        second(d,out,8192);
    });
}
int main(){
    auto s=mem(132*Mi),d=mem(132*Mi),out=mem(36*Mi);
    for(int g:{0,1,2,5}){
        for(size_t kb:{16,512,16384,131072}){
            auto n=kb*1024;
            micro<load16,16>("read",s,d,n,g);
            micro<hint16,16>("hint",s,d,n,g);
            micro<copy16,32>("copy",s,d,n,g);
            micro<write16,16>("write",s,d,n,g);
            if(kb==16){
                micro<hotOuter,134>("portsO",s,d,n,g);
                micro<hotInner,116>("portsI",s,d,n,g);
            }
            if(kb==131072)micro<nt16,16>("nt",s,d,n,g);
        }
        stream<outplain,inplain>("plain",s,d,out,g);
        stream<outburst,inburst>("burst",s,d,out,g);
        stream<outh4,inh4>("h4",s,d,out,g);
        stream<outh16,inh16>("h16",s,d,out,g);
        stream<outh64,inh64>("h64",s,d,out,g);
    }
    std::free(s);std::free(d);std::free(out);
}
