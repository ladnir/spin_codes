// Original K=2^20 path. Measure the cost of explicit reads as well as the scan.
#include "prelude.h"
using K=Kernel<3>;
constexpr size_t N=1<<20;
static void readLines(const void* src,size_t n){
    auto x=static_cast<const char*>(src);
    for(size_t j=0;j<n;j+=64)
        asm volatile("vmovdqu64 (%0), %%zmm0"::"r"(x+j):"zmm0","memory");
}
int main(int argc,char** argv){
    require(argc==5,"args");
    const int seed=atoi(argv[1]),passes=atoi(argv[2]),reps=atoi(argv[3]);
    for(unsigned c=0;c<256;c++)mats[c]=c2::rs8AffineMatrix(c);
    initTable(table);
    table[19]=table[13]^_mm512_set1_epi64(c2::rs8AffineMatrix(1));
    P p(N,seed);
    p.stride=p.rows+152;
    c2::BenchPayload in(N),tmp(p.scratch()),out(p.n),ref(p.n),dummy(N/4);
    produce(in.p,N);reference<4>(p,in.p,ref.p);
    for(auto& x:p.stripedRoute)x*=2;
    printf("dense %d %lu\n",seed,hash(ref.p,p.n));
    for(int pass=0;pass<passes;++pass)for(char code:std::string(argv[4])){
        int e=code-'0';
        std::array<int,9> masks={0,2,4,6,1,3,5,7,8};
        if(pass%2)std::reverse(masks.begin(),masks.end());
        std::rotate(masks.begin(),masks.begin()+(pass/2*4+seed+e)%masks.size(),masks.end());
        Counters cnt(sets[e]);
        for(int m:masks){
            for(int i=0;i<reps;++i){
                produce(in.p,N);
                auto a=cnt.get();
                outerAsm<K::a,K::b,K::left,K::right,K::tile,K::width,K::pitch,K::reverse,K::ahead>(p,in.p,tmp.p);
                auto b=cnt.get();
                if(m&1)for(int j=0;j<256;++j)readLines(tmp.p+j*p.stride,p.rows*16);
                if(m&2)readLines(p.stripedRoute.data(),p.n*2);
                if(m&4)readLines(p.stripedRefresh.data(),p.n/2);
                if(m&8)readLines(dummy.p,N*4);
                _mm_lfence();
                auto c=cnt.get();
                K::inner(tmp.p,out.p,p.stripedRoute.data(),p.stripedRefresh.data(),p.rows,table);
                auto d=cnt.get();
                require(d.on-a.on==d.run-a.run,"multiplexed");
                printf("%d %d %d %d %lu %lu %lu %lu %lu %lu\n",pass,e,m,i,b.v[0]-a.v[0],
                       c.v[0]-b.v[0],d.v[0]-c.v[0],d.v[1]-c.v[1],d.v[2]-c.v[2],d.v[3]-c.v[3]);
            }
            require(std::equal(out.p,out.p+p.n,ref.p),"exact output");
        }
    }
    puts("verified");
}
