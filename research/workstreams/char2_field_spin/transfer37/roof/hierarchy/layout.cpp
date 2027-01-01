// Diagnostic only. Compute the new physical positions off the clock.
// Every address still delivers its original record. No change to output order.
#include "prelude.h"
#include <numeric>
using K=Kernel<17>;
static constexpr size_t n=1<<20;
static void refill(const P& p,B* to,const B* from){
    for(size_t r=0;r<256;++r){
        const size_t i=r*p.stride;
        for(size_t j=i;j<i+p.rows;j+=16){
            #pragma GCC unroll 4
            for(int l=0;l<16;l+=4)
                _mm512_stream_si512((V*)(to+j+l),_mm512_load_si512(from+j+l));
        }
    }
    _mm_sfence();
}
int main(){
    for(unsigned c=0;c<256;c++)mats[c]=c2::rs8AffineMatrix(c);
    initTable(table);
    table[19]=table[13]^_mm512_set1_epi64(c2::rs8AffineMatrix(1));
    P p(n,271);
    p.stride=p.rows+152;
    c2::BenchPayload in(n),orig(p.scratch()),tmp(p.scratch()),scratch(p.scratch()),out(p.n),ref(p.n);
    produce(in.p,n);
    reference<4>(p,in.p,ref.p);
    outerAsm<K::a,K::b,K::left,K::right,K::tile,K::width,K::pitch,K::reverse,K::ahead>(p,in.p,orig.p);
    std::vector<uint16_t> route(p.n),positions(p.rows);
    for(int pass=0;pass<3;++pass){
        std::array<size_t,8> sizes={8192,4096,2048,1024,512,256,64,1};
        if(pass==1)std::reverse(sizes.begin(),sizes.end());
        if(pass==2)std::rotate(sizes.begin(),sizes.begin()+3,sizes.end());
        for(auto win:sizes){
            for(size_t i=0;i<p.n;i+=win){
                auto* from=orig.p+i/p.rows*p.stride;
                auto* to=tmp.p+i/p.rows*p.stride;
                std::iota(positions.begin(),positions.begin()+win,0);
                auto src=[&](size_t j){return p.stripedRoute[i+j];};
                std::sort(positions.begin(),positions.begin()+win,[&](auto a,auto b){return src(a)<src(b);});
                for(size_t k=0;k<win;k++){
                    size_t j=positions[k],dst=i%p.rows+k;
                    require(src(j)<p.rows && (win!=p.rows || dst==src(j)),"physical index");
                    to[dst]=from[src(j)];
                    route[i+j]=uint16_t(2*dst);
                }
            }
            for(int g:{0,1,2,3,4,5}){
                Counters cnt(groups[g]);
                for(int r=-3;r<9;r++){
                    refill(p,scratch.p,tmp.p);
                    auto a=cnt.get();
                    auto t=Clock::now();
                    K::inner(scratch.p,out.p,route.data(),p.stripedRefresh.data(),p.rows,table);
                    auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();
                    auto b=cnt.get();
                    require(b.on-a.on==b.run-a.run,"multiplexed");
                    if(r>=0)printf("win%zu %d %zu %d %d %ld %lu %lu %lu %lu\n",win,pass,n,g,r,long(ns),
                        b.v[0]-a.v[0],b.v[1]-a.v[1],b.v[2]-a.v[2],b.v[3]-a.v[3]);
                }
            }
            require(std::equal(out.p,out.p+p.n,ref.p),"layout mismatch");
            printf("# verified %zu %d %lu\n",win,pass,hash(out.p,p.n));
        }
    }
}
