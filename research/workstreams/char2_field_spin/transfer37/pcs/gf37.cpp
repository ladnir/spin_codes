#define HDGROUP_COSET_PIPELINE 1
#define HDGROUP_COSET_PIPELINE_STREAM 0
#include "base.inc"
#include <mutex>
#include <utility>
#include <memory>
using P=Plan<4>;
using B=Block;
using V=__m512i;
using u64=uint64_t;
namespace hd=c2::hdgroup;
alignas(64) static u64 mats[256];
alignas(64) static V table[32];
#include "table.h"
#include "outer.h"
#include "wrap.h"
KERNEL(30,p3_0,p3_32,mix_cache1_1_128,mix_wb_1_128,scanPad1,4,1,1,128,0,2)

// Four simultaneous 16-by-16 byte transposes. A batch is 64 field elements.
static inline __attribute__((always_inline)) void transpose(V *x) {
    V y[16];
    #define LEVEL(bits,a,b) \
    _Pragma("GCC unroll 8") \
    for(int i=0;i<8;i++){b[i]=_mm512_unpacklo_epi##bits(a[2*i],a[2*i+1]); \
                           b[i+8]=_mm512_unpackhi_epi##bits(a[2*i],a[2*i+1]);}
    LEVEL(8,x,y)
    LEVEL(16,y,x)
    LEVEL(32,x,y)
    LEVEL(64,y,x)
    #undef LEVEL
    #pragma GCC unroll 16
    for(int i=0;i<16;i++){
        int j=((i&1)<<3)|((i&2)<<1)|((i&4)>>1)|(i>>3);
        if(i<j)std::swap(x[i],x[j]);
    }
}
extern "C" void gf37_basis(const u64 *m,const void *in,void *out,size_t n) noexcept {
    auto src=static_cast<const V*>(in);
    auto dst=static_cast<V*>(out);
    for(size_t p=0;p<n/4;p+=16){
        V x[16], y[16];
        #pragma GCC unroll 16
        for(int i=0;i<16;i++)x[i]=_mm512_loadu_si512(src+p+i);
        transpose(x);
        #pragma GCC unroll 4
        for(int i=0;i<16;i++){
            auto prod=[&](int j){return _mm512_gf2p8affine_epi64_epi8(x[j],_mm512_set1_epi64(m[16*i+j]),0);};
            V a=prod(0), b=prod(1);
            #pragma GCC unroll 3
            for(int j=2;j<14;j+=4){
                a=_mm512_ternarylogic_epi64(a,prod(j),prod(j+1),0x96);
                b=_mm512_ternarylogic_epi64(b,prod(j+2),prod(j+3),0x96);
            }
            y[i]=_mm512_ternarylogic_epi64(a,b,prod(14)^prod(15),0x96);
        }
        transpose(y);
        #pragma GCC unroll 16
        for(int i=0;i<16;i++)_mm512_storeu_si512(dst+p+i,y[i]);
    }
}
static void run(const P& p,const B* x,B* tmp,B* y){
    if(p.k==(1u<<20)){
        feed<3>(p,x,tmp);
        lane2(tmp,y,p.stripedRoute.data(),p.stripedRefresh.data(),p.rows,table);
    }else{
        using K=Kernel<30>;
        outerAsm<K::a,K::b,K::left,K::right,K::tile,K::width,K::pitch,K::reverse,K::ahead>(p,x,tmp);
        K::inner(tmp,y,p.stripedRoute.data(),p.stripedRefresh.data(),p.rows,table);
    }
    _mm_sfence();
}
extern "C" P *gf37_new(size_t k,unsigned seed) noexcept {
    try{
        if(k!=65536 && k!=262144 && k!=1048576)return nullptr;
        static std::once_flag flag;
        std::call_once(flag,[]{
            for(unsigned i=0;i<256;i++)mats[i]=c2::rs8AffineMatrix(i);
            initTable(table);
            table[19]=table[13]^_mm512_set1_epi64(c2::rs8AffineMatrix(1));
        });
        auto p=std::make_unique<P>(k,seed);
        c2::BenchPayload in(k),out(p->n),ref(p->n);
        produce(in.p,k);
        reference<4>(*p,in.p,ref.p);
        p->stride=p->rows+4*(k==1048576?38:1);
        for(auto& x:p->stripedRoute)x*=2;
        c2::BenchPayload tmp(p->scratch());
        run(*p,in.p,tmp.p,out.p);
        require(std::equal(out.p,out.p+p->n,ref.p),"native dense reference");
        return p.release();
    }catch(...){return nullptr;}
}
struct Work{
    size_t k;
    c2::BenchPayload input,tmp,encoded;
    explicit Work(const P& p):k(p.k),input(k),tmp(p.scratch()),encoded(2*k){}
};
extern "C" Work *gf37_work(const P *p) noexcept {
    try{return new Work(*p);}catch(...){return nullptr;}
}
extern "C" void gf37_delete(P *p) noexcept {delete p;}
extern "C" void gf37_free(Work *w) noexcept {delete w;}
// Diagnostic time for the canonical-to-byte conversion within a commit.
static thread_local uint64_t basis_ns;
extern "C" uint64_t gf37_basis_ns() noexcept {return std::exchange(basis_ns,0);}
extern "C" int gf37_encode(const P *p,Work *w,const u64* to,const u64* from,
                            const void *x,void *y,bool storage) noexcept {
    if(p->k!=w->k || (storage && (uintptr_t(y)&63)))return 1;
    const auto start=Clock::now();
    gf37_basis(to,x,w->input.p,p->k);
    if(storage)basis_ns+=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
    run(*p,w->input.p,w->tmp.p,storage?static_cast<B*>(y):w->encoded.p);
    if(!storage)gf37_basis(from,w->encoded.p,y,p->n);
    return 0;
}
