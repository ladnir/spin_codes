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
#if SCAN
#include "table.h"
extern "C" void scanAsm(const void*,void*,const uint16_t*,const void*,size_t,const void*);
#endif
template<int off,bool hand> inline __attribute__((always_inline))
void prefix(const B* src,V* x){
    if constexpr(hand){
        if constexpr(off)parity32(src,x,mats);else parity0(src,x,mats);
    }else for(unsigned r=0;r<4;r++){
        c2::c8Unroll(std::make_index_sequence<32>{},[&](auto j){x[r*32+j]=_mm512_loadu_si512(src+4*(r*32+j));});
        hd::rsPrefix<32,off>(x+r*32);
    }
}
template<unsigned off,int variant,bool nt>
HD35_NOINLINE void half(const B* src,B* tmp,size_t stride,const uint8_t* keys){
    V x[128];
    prefix<off,(variant&1)!=0>(src,x);
    if constexpr(variant&2)mixAsm(x,tmp+off*4*stride,16*stride,keys+off*36,off);
    else for(unsigned j=0;j<32;j+=2){
        V even[4],odd[4];
        auto coeff=_mm512_set1_epi8(off+j);
        c2::c8Unroll(std::make_index_sequence<4>{},[&](auto r){
            V a=x[j+32*r],b=x[j+32*r+1];
            even[r]=a^_mm512_gf2p8mul_epi8(b,coeff);odd[r]=even[r]^b;
        });
        hd::mixStore<4,nt>(even,off+j,tmp,stride,keys,nullptr);
        hd::mixStore<4,nt>(odd,off+j+1,tmp,stride,keys,nullptr);
    }
}
template<int variant,bool nt=true>
HD35_NOINLINE void producePlanes(const P& p,const B* input,B* tmp){
    for(size_t i=0;i<p.rows;i+=32){
        for(size_t g=i;g<i+32;g+=4)
            half<0,variant,nt>(input+g*128,tmp+g,p.stride,p.preparedBefore.data()+g*hd::beforeRegions<4>);
        for(size_t g=i;g<i+32;g+=4)
            half<32,variant,nt>(input+g*128,tmp+g,p.stride,p.preparedBefore.data()+g*hd::beforeRegions<4>);
    }
    for(int c=0;c<256;c++)_mm512_store_si512(tmp+c*p.stride+p.rows,_mm512_setzero_si512());
    _mm_sfence();
}
template<int mode> inline void outerStage(const P& p,const B* src,B* tmp){
    if constexpr(mode==0)hd::forward<4,true,32>(p.k,p.stride,src,tmp,p.preparedBefore.data(),nullptr);
    else if constexpr(mode==4)hd::forward<4,false,4>(p.k,p.stride,src,tmp,p.preparedBefore.data(),nullptr);
    else producePlanes<mode>(p,src,tmp);
}
template<int id> inline void scanStage(const P& p,const B* tmp,B* out){
    if constexpr(id==4)inner<true>(p,tmp,out);
#if SCAN
    else if constexpr(id>=5)scanAsm(tmp,out,p.stripedRoute.data(),p.stripedRefresh.data(),p.rows,table);
#endif
    else peach::scan<true>(p,p.stripedRoute.data(),tmp,out);
}
template<int off> void checkPrefix(const B* src){
    alignas(64) V a[128],b[128];
    prefix<off,false>(src,a);prefix<off,true>(src,b);
    require(!memcmp(a,b,sizeof a),"prefix mismatch");
}
// 0..3 cross two substitutions, 4 cached scratch, +5 adds asm scan.
template<int id> HD35_NOINLINE void trial(P& p,B* in,B* tmp,B* out,B* ref,size_t planes,int reps,int pass,int group){
    constexpr int om=id%5;
    if constexpr(id!=4)for(auto& x:p.stripedRoute)x*=2;
    if(!reps){
        memset(out,0xad,16*p.n);
        memset(tmp,0xbd,16*p.scratch());
        outerStage<om>(p,in,tmp);scanStage<id>(p,tmp,out);
        require(std::equal(out,out+p.n,ref),"reference mismatch");
        printf("check,%zu,%d,%lu\n",p.k,id,hash(out,p.n));
    }else{
        Counters cnt(sets[group]);
        const int repeat=planes>1?1:std::max(1,int(65536/p.k));
        for(int i=-3;i<reps;i++){
            if(planes==1&&repeat==1)produce(in,p.k);
            const auto a=cnt.get();auto begin=Clock::now();
            Sample mid{};
            if(group==2){
                for(int j=0;j<repeat;j++)
                    for(size_t t=0;t<planes;t++){
                        outerStage<om>(p,in+t*p.k,tmp);
                        scanStage<id>(p,tmp,out+t*p.n);
                    }
            }else{
                for(int j=0;j<repeat;j++)outerStage<om>(p,in,tmp);
                mid=cnt.get();
                for(int j=0;j<repeat;j++)scanStage<id>(p,tmp,out);
            }
            auto elapsed=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-begin).count();
            const auto b=cnt.get();
            require(b.on-a.on==b.run-a.run,"multiplexed");
            if(i<0)continue;
            auto log=[&](char phase,const Sample& x,const Sample& y){
                printf("time,%zu,%zu,%d,%d,%d,%d,%c,%d,%ld,%lu,%lu,%lu,%lu\n",
                       p.k,planes,id,pass,i,group,phase,repeat,long(elapsed),
                       y.v[0]-x.v[0],y.v[1]-x.v[1],y.v[2]-x.v[2],y.v[3]-x.v[3]);
            };
            if(group==2)log('T',a,b);
            else{log('O',a,mid);log('I',mid,b);}
        }
        printf("digest,%zu,%zu,%d,%lu\n",p.k,planes,id,hash(out,p.n*planes));
    }
    if constexpr(id!=4)for(auto& x:p.stripedRoute)x/=2;
}
int main(int argc,char** argv){
    if(argc!=8)return 2;
    setvbuf(stdout,nullptr,_IOLBF,0);
    int lg=atoi(argv[1]), seed=atoi(argv[2]),fresh=atoi(argv[3]),reps=atoi(argv[4]),passes=atoi(argv[5]),group=atoi(argv[6]);
    std::string order(argv[7]);
    require(lg>=13&&lg<=20&&passes>0&&passes<=10&&reps>=0&&reps<=201&&(!fresh||group==2)&&group>=0&&group<10&&!order.empty(),"args");
    for(unsigned c=0;c<256;c++)mats[c]=c2::rs8AffineMatrix(c);
#if SCAN
    initTable(table);
#endif
    P p(size_t(1)<<lg,seed);
    require(p.rows%64==0&&p.rows<=32768,"rows");
    size_t planes=fresh?(1ull<<25)/p.k:1;
    c2::BenchPayload in(p.k*planes),out(p.n*planes),tmp(p.scratch()),ref(p.n);
    produce(in.p,p.k*planes);
    if(!reps){
        for(size_t i=0;i<8192;i+=512){checkPrefix<0>(in.p+i);checkPrefix<32>(in.p+i);}
        reference<4>(p,in.p,ref.p);
    }
    for(int j=0;j<passes;j++){
        auto seq=order;
        if(j&1)std::reverse(seq.begin(),seq.end());
        std::rotate(seq.begin(),seq.begin()+(j/2)%seq.size(),seq.end());
        for(char v:seq)switch(v){
#define GO(n) case '0'+n:trial<n>(p,in.p,tmp.p,out.p,ref.p,planes,reps,j,group);break
        GO(0);GO(1);GO(2);GO(3);GO(4);
#if SCAN
        GO(5);GO(6);GO(7);GO(8);GO(9);
#endif
        default:return 3;
        }
    }
}
