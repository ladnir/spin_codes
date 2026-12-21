#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <immintrin.h>
#include <spin/PreparedEncoder.h>
using Clock=std::chrono::steady_clock;
static double now(){return std::chrono::duration<double,std::milli>(Clock::now().time_since_epoch()).count();}
struct Times {double setup=0,inner=0,outer=0;};
static Times last;
static const uint32_t* routes;
extern "C" void __real_spin_reverse_split(const void*,const void*,size_t,void*,const void*);
extern "C" void __real_spin_transpose_outer(const void*,void*,const void*,size_t);
extern "C" void __wrap_spin_reverse_split(const void* a,const void* b,size_t c,void* d,const void* e) {
    routes=static_cast<const uint32_t*>(e)-16*(c-1);
    auto start=now();
    __real_spin_reverse_split(a,b,c,d,e);
    last.inner=now()-start;
}
extern "C" void __wrap_spin_transpose_outer(const void* a,void* b,const void* c,size_t d) {
    auto start=now();
    __real_spin_transpose_outer(a,b,c,d);
    last.outer=now()-start;
#ifndef REPLAY
    std::printf("split %.7f %.7f %.7f\n",last.setup,last.inner,last.outer);
#endif
    last.setup=0;
}
#ifndef REPLAY
extern "C" void __real__ZN4spin15PreparedEncoder11setCodeSeedENS_8CodeSeedE(spin::PreparedEncoder*,spin::CodeSeed);
extern "C" void __wrap__ZN4spin15PreparedEncoder11setCodeSeedENS_8CodeSeedE(spin::PreparedEncoder* p,spin::CodeSeed s){
    auto start=now();__real__ZN4spin15PreparedEncoder11setCodeSeedENS_8CodeSeedE(p,s);last.setup=now()-start;
}
#else
#include <cstring>
#include <sys/mman.h>
using namespace spin;
struct Record { uint64_t lo,hi; };
constexpr size_t K=1<<20, bytes=K*32;
Record* alloc(){
    auto p=mmap(nullptr,bytes,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);
    if(p==MAP_FAILED)std::abort();
    madvise(p,bytes,MADV_HUGEPAGE);
    return static_cast<Record*>(p);
}
// Generate the same 32 MiB without reading it back through cache.
__attribute__((noinline)) void fill(Record* p,bool read,const Record* src) {
    auto step=_mm512_set1_epi64(0x6a09e667f3bcc909ULL);
    auto v=_mm512_set_epi64(3,1,4,1,5,9,2,6);
    for(size_t i=0;i<K*2;i+=4){
        v=_mm512_add_epi64(v,step);
        if(read && i+8<K*2) _mm_prefetch(reinterpret_cast<const char*>(src+i+8),_MM_HINT_NTA);
        auto x=read?_mm512_load_si512(src+i):v;
        _mm512_stream_si512(reinterpret_cast<__m512i*>(p+i),x);
    }
    _mm_mfence();
}
int main(int argc,char** argv){
    int mode=std::atoi(argv[1]); // 0 full, 1 static bank, 2 refreshed bank, 3 shadow bank
    bool read=std::atoi(argv[2]);
    auto* buf=alloc();auto* src=alloc();auto* ref=alloc();
    fill(src,false,nullptr);
    CodeSpec spec{K,Parameters::PacketRs8T64,41,73};
    SetupOptions opt{mode?SetupMode::BankedHeuristic:SetupMode::Full};
    PreparedEncoder enc(spec,opt);
    auto w=enc.make_workspace();
    auto w2=enc.make_workspace();
    const bool inspect=argc>3;
    static uint8_t cached[1<<20],prev[1<<20];
    PreparedEncoder shadow(spec,SetupOptions{SetupMode::BankedHeuristic});
    for(unsigned i=0;i<59;++i){
        CodeSeed seed{1234+i,8910+i};
        if(mode==4)seed.route=41;
        if(mode==5)seed.inner=73;
        if(mode==6)enc.setCodeSeed(seed);
        if(mode==7)enc.setCodeSeed({9999+i,7777+i});
        fill(buf,read,src);
        auto a=now();
        if(mode==2 || mode==4 || mode==5 || mode==8)enc.setCodeSeed(seed);
        if(mode==7)enc.setCodeSeed({41,73});
        if(mode==3)shadow.setCodeSeed(seed);
        auto b=now();
        auto desc=enc.descriptor();
        enc.transpose_inplace<Record>({buf,2*K},(mode==8 && (i%2))?w2:w);
        auto c=now();
        auto first=last;
        if(i<3)std::memcpy(ref,buf,bytes/2);
        fill(buf,read,src);
        auto d=now();
        enc.transpose_inplace<Record>({buf,2*K},(mode==8 && (i%2))?w2:w);
        auto e=now();
        if(desc!=enc.descriptor() || (i<3 && std::memcmp(buf,ref,bytes/2)))std::abort();
        if(inspect) {
            size_t changed=0;
            std::memset(cached,0,sizeof(cached));
            for(size_t j=(32-22)*1024*16;j<32*1024*16;++j) {
                size_t line=routes[j]/64;
                if(line>=sizeof(cached) || cached[line]) std::abort();
                cached[line]=1;
                changed+=!prev[line];
            }
            std::memcpy(prev,cached,sizeof(cached));
            if(i>=8)std::printf("change %zu\n",changed);
        } else if(i>=8)std::printf("run %.7f %.7f %.7f %.7f %.7f %.7f %.7f\n",b-a,first.inner,first.outer,c-b,last.inner,last.outer,e-d);
    }
}
#endif
