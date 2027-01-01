// Isolate scan service at the original region size. Each call starts at state zero.
#include "prelude.h"
#include "short.h"
const size_t N=1<<20;
template<int id,int count> void measure(const P& p,B* tmp,B* out,B* ref,int pass,int e){
    constexpr size_t words=count*8192;
    auto invoke=[&](B* end){Piece<id,count>::fn(tmp,end,p.stripedRoute.data(),p.stripedRefresh.data(),8192,table);};
    Counters cnt(sets[e]);
    for(int j=-3;j<17;++j){
        auto a=cnt.get();
        for(size_t k=0;k<2*N;k+=words)invoke(out+k);
        auto b=cnt.get();
        require(b.on-a.on==b.run-a.run,"multiplexed");
        if(j>=0)printf("%d %d %d %d %d %lu %lu %lu %lu\n",count,id,pass,e,j,b.v[0]-a.v[0],b.v[1]-a.v[1],b.v[2]-a.v[2],b.v[3]-a.v[3]);
    }
    for(size_t k=0;k<2*N;k+=words)require(std::equal(out+k,out+k+words,ref),"hot mismatch");
}
int main(){
    for(unsigned c=0;c<256;c++)mats[c]=c2::rs8AffineMatrix(c);
    initTable(table);
    table[19]=table[13]^_mm512_set1_epi64(c2::rs8AffineMatrix(1));
    P p(N,271);
    p.stride=p.rows+152;
    c2::BenchPayload in(N),tmp(p.scratch()),out(p.n),ref(p.n);
    produce(in.p,N);reference<4>(p,in.p,ref.p);
    for(auto& x:p.stripedRoute)x*=2;
    using K=Kernel<0>;
    outerAsm<K::a,K::b,K::left,K::right,K::tile,K::width,K::pitch,K::reverse,K::ahead>(p,in.p,tmp.p);
    for(int pass=0;pass<4;++pass){
        std::array<int,4> ids={0,2,3,4};
        if(pass&1)std::reverse(ids.begin(),ids.end());
        std::rotate(ids.begin(),ids.begin()+pass/2,ids.end());
        for(int count:{4,64,256})for(int e:{4,3,6})for(int id:ids)switch(count*10+id){
#define RUN(n,i) case 10*n+i:measure<i,n>(p,tmp.p,out.p,ref.p,pass,e);break;
#define SET(n) RUN(n,0) RUN(n,2) RUN(n,3) RUN(n,4)
            SET(4) SET(64) SET(256)
#undef RUN
#undef SET
        }
    }
    puts("verified");
}
