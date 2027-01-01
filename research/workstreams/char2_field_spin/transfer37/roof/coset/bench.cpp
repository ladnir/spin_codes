#define HDGROUP_COSET_PIPELINE 1
#define HDGROUP_COSET_PIPELINE_STREAM 0
#include "split.h"
#include "base.inc"
#include <algorithm>
#include <array>
#include <string>
#include <cstdio>
#include <cstdlib>
using P=Plan<4>;
using B=Block;
using V=__m512i;
using u64=uint64_t;
namespace hd=c2::hdgroup;
#include "schedule.h"
#include "counters.h"
alignas(64) static u64 mats[256];
alignas(64) static V table[32];
extern "C" void parity0(const void*,void*,const u64*);
extern "C" void parity32(const void*,void*,const u64*);
extern "C" void mixAsm(const void*,void*,size_t,const uint8_t*,unsigned);
#include "table.h"
extern "C" void scanAsm(const void*,void*,const uint16_t*,const void*,size_t,const void*);


extern "C" void mixCache(const void*,void*,size_t,const uint8_t*,unsigned);
extern "C" void scan128(const void*,void*,const uint16_t*,const void*,size_t,const void*,void*);
extern "C" void scanTight(const void*,void*,const uint16_t*,const void*,size_t,const void*,void*);

template<int side,bool cached>
HD35_NOINLINE static void group(const B* src,B* dst,size_t stride,const uint8_t* key){
    alignas(64) V x[128];
    if constexpr(side)parity32(src,x,mats);else parity0(src,x,mats);
    if constexpr(cached)mixCache(x,dst,stride*16,key+side*1152,side*32);
    else mixAsm(x,dst,stride*16,key+side*1152,side*32);
}
template<int side,bool cached,bool tight>
HD35_NOINLINE static void one(const P& p,const B* input,B* tmp){
    size_t stride=tight?p.rows:p.stride;
    for(size_t g=0;g<p.rows;g+=4)
        group<side,cached>(input+128*g,tmp+g,stride,p.preparedBefore.data()+g*hd::beforeRegions<4>);
    if constexpr(!tight)for(int r=0;r<128;r++)_mm512_store_si512(tmp+r*stride+p.rows,_mm512_setzero_si512());
    if constexpr(!cached)_mm_sfence();
}
template<bool cached>
HD35_NOINLINE static void both(const P& p,const B* input,B* tmp){
    constexpr unsigned tile=cached?4:32;
    for(size_t i=0;i<p.rows;i+=tile){
        for(size_t g=i;g<i+tile;g+=4)
            group<0,cached>(input+128*g,tmp+g,p.stride,p.preparedBefore.data()+g*hd::beforeRegions<4>);
        for(size_t g=i;g<i+tile;g+=4)
            group<1,cached>(input+128*g,tmp+128*p.stride+g,p.stride,p.preparedBefore.data()+g*hd::beforeRegions<4>);
    }
    for(int r=0;r<256;r++)_mm512_store_si512(tmp+r*p.stride+p.rows,_mm512_setzero_si512());
    if constexpr(!cached)_mm_sfence();
}
template<int side,bool tight> inline void consume(const P& p,const B* tmp,B* out,V* q){
    const auto offset=side*p.k;
    const auto* route=p.stripedRoute.data()+offset;
    const auto* refresh=p.stripedRefresh.data()+offset/64;
    if constexpr(tight)scanTight(tmp,out+offset,route,refresh,p.rows,table,q);
    else scan128(tmp,out+offset,route,refresh,p.rows,table,q);
}
struct Profile{Counters* cnt; Sample mark[5];};
// Modes 3 and 4 call the very same machine function. Only second differs.
template<int mode,bool cached,bool tight,bool profile>
HD35_NOINLINE static void encodePair(const P& p,const B* input,B* tmp,B* second,B* out,Profile& rec){
    alignas(64) V q[4]{};
    if constexpr(profile)rec.mark[0]=rec.cnt->get();
    if constexpr(mode<2)both<cached>(p,input,tmp);
    else one<0,cached,tight>(p,input,tmp);
    if constexpr(profile)rec.mark[1]=rec.cnt->get();
    if constexpr(mode==2)one<1,cached,tight>(p,input,second);
    if constexpr(mode==0)scanAsm(tmp,out,p.stripedRoute.data(),p.stripedRefresh.data(),p.rows,table);
    else consume<0,tight>(p,tmp,out,q);
    if constexpr(profile)rec.mark[2]=rec.cnt->get();
    if constexpr(mode==3)one<1,cached,tight>(p,input,second);
    if constexpr(profile)rec.mark[3]=rec.cnt->get();
    if constexpr(mode!=0)consume<1,tight>(p,second,out,q);
    if constexpr(profile)rec.mark[4]=rec.cnt->get();
}
template<int id> struct Layout {
    static constexpr bool tight=id>=10;
    static constexpr bool cached=tight?id>=12:id>=5;
    static constexpr int mode=tight?3:std::min(id%5,3);
    static constexpr bool reuse=tight?(id%2==1):id%5==4;
};
template<int id> HD35_NOINLINE static void trial(P& p,B* in,B* tmp,B* out,B* ref,size_t planes,int reps,int pass,int event){
    using L=Layout<id>;
    const auto half=128*(L::tight?p.rows:p.stride);
    const auto extent=half*(L::reuse?1:2);
    if(!reps){
        // Guard both ends of the exact footprint in correctness runs.
        size_t bytes=extent*sizeof(B);
        require(bytes%4096==0,"pages");
        auto m=(char*)mmap(nullptr,bytes+8192,PROT_NONE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);
        require(m!=MAP_FAILED && !mprotect(m+4096,bytes,PROT_READ|PROT_WRITE),"guard");
        B* x=(B*)(m+4096);
        memset(x,0xa5,bytes);
        memset(out,0xd3,16*p.n);
        Profile rec{};
        encodePair<L::mode,L::cached,L::tight,false>(p,in,x,L::reuse?x:x+half,out,rec);
        require(std::equal(out,out+p.n,ref),"dense mismatch");
        printf("check,%zu,%d,%zu,%lu\n",p.k,id,bytes,hash(out,p.n));
        require(!munmap(m,bytes+8192),"unmap");
        return;
    }
    B* second=L::reuse?tmp:tmp+half;
    Counters cnt(sets[event]);
    Profile rec{&cnt,{}};
    for(int j=-3;j<reps;j++){
        if(planes==1)produce(in,p.k);
        auto a=cnt.get();
        auto start=Clock::now();
        if(event==2){
            for(size_t r=0;r<planes;r++)
                encodePair<L::mode,L::cached,L::tight,false>(p,in+r*p.k,tmp,second,out+r*p.n,rec);
        }else encodePair<L::mode,L::cached,L::tight,true>(p,in,tmp,second,out,rec);
        auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
        auto b=cnt.get();
        require(b.on-a.on==b.run-a.run,"multiplexed");
        if(j<0)continue;
        auto line=[&](int t,const Sample& x,const Sample& y){
            printf("time,%zu,%zu,%d,%d,%d,%d,%d,%ld,%lu,%lu,%lu,%lu\n",p.k,planes,id,pass,j,event,t,
                long(ns),y.v[0]-x.v[0],y.v[1]-x.v[1],y.v[2]-x.v[2],y.v[3]-x.v[3]);
        };
        line(0,a,b);
        if(event!=2)for(int t=1;t<=4;t++)line(t,rec.mark[t-1],rec.mark[t]);
    }
    printf("hash,%zu,%zu,%d,%lu\n",p.k,planes,id,hash(out,p.n*planes));
}
int main(int argc,char** argv){
    if(argc!=8)return 2;
    setvbuf(stdout,nullptr,_IOLBF,0);
    int lg=atoi(argv[1]), seed=atoi(argv[2]),fresh=atoi(argv[3]),reps=atoi(argv[4]),passes=atoi(argv[5]),group=atoi(argv[6]);
    std::string order(argv[7]);
    require(lg>=13&&lg<=20&&passes>0&&passes<=10&&reps>=0&&reps<=201&&(!fresh||group==2)&&group>=0&&group<10&&!order.empty(),"args");
    for(unsigned c=0;c<256;c++)mats[c]=c2::rs8AffineMatrix(c);
    initTable(table);

    P p(size_t(1)<<lg,seed);
    require(p.rows%64==0&&p.rows<=32768,"rows");
    size_t planes=fresh?(1ull<<25)/p.k:1;
    c2::BenchPayload in(p.k*planes),out(p.n*planes),tmp(p.scratch()),ref(p.n);
    produce(in.p,p.k*planes);
    if(!reps)reference<4>(p,in.p,ref.p);
    for(auto& x:p.stripedRoute)x*=2;
    for(int j=0;j<passes;j++){
        auto seq=order;
        if(j&1)std::reverse(seq.begin(),seq.end());
        std::rotate(seq.begin(),seq.begin()+(j/2)%seq.size(),seq.end());
        for(char v:seq)switch(v){
#define GO(n) case (n<10?'0'+n:'a'+n-10):trial<n>(p,in.p,tmp.p,out.p,ref.p,planes,reps,j,group);break
        GO(0);GO(1);GO(2);GO(3);GO(4);

        GO(5);GO(6);GO(7);GO(8);GO(9);GO(10);GO(11);GO(12);GO(13);

        default:return 3;
        }
    }
}
