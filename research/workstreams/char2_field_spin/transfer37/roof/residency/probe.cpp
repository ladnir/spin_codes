#include "prelude.h"
#include <cstring>
using K=Kernel<3>;
using R=sr::ByteDiagonalRefresh;
constexpr size_t N=1<<20, L=8192, rows=256;
struct Row {const B* data; const uint16_t* index; const R* key; const B* future;};
static_assert(sizeof(Row)==32 && sizeof(R)==32 && sizeof(B)==16);
extern "C" void scanRows(const Row*,B*,void*,const Row*,size_t,const void*);
struct Case {int s,r,f,chunk,mask;};
struct alignas(64) PlanRows {Row d[rows]; Case c; u64 digest;};

static inline void touch(const void* start,size_t n){
    auto x=static_cast<const char*>(start);
    for(size_t j=0;j<n;j+=64)
        asm volatile("vmovdqu64 (%0), %%zmm0"::"r"(x+j):"zmm0","memory");
}
static void prepare(const Row* d,int n,int mask){
    // Metadata last. Never touch a line outside the selected chunk's arrays,
    // except for any incidental hardware prefetch.
    for(int bit:{1,2,4})if(mask&bit)
        for(int j=0;j<n;++j){
            if(bit==1)touch(d[j].data,L*16);
            if(bit==2)touch(d[j].index,L*2);
            if(bit==4)touch(d[j].key,L/2);
        }
    _mm_lfence();
}
static void run(int seed,int kind,int passes,int reps,const std::string& groups){
    P p(N,seed);
    p.stride=p.rows+152;
    require(p.rows==L && p.n==2*N,"plan");
    c2::BenchPayload in(N),tmp(p.scratch()),out(p.n),ref(p.n),copy(p.scratch());
    produce(in.p,N);
    reference<4>(p,in.p,ref.p);
    for(auto& x:p.stripedRoute)x*=2;
    auto outer=[&]{outerAsm<K::a,K::b,K::left,K::right,K::tile,K::width,K::pitch,K::reverse,K::ahead>(p,in.p,tmp.p);};
    auto index=p.stripedRoute.data();
    auto key=p.stripedRefresh.data();
    auto standard=[&]{K::inner(tmp.p,out.p,index,key,L,table);};
    outer();standard();
    require(std::equal(out.p,out.p+p.n,ref.p),"dense");
    printf("dense %d %d %lu\n",seed,kind,hash(ref.p,p.n));
    std::vector<Case> cases;
    auto ring=[&](int s,int r,int f){cases.push_back({s,r,f,256,0});};
    if(kind==0 || kind==1){
        if(kind==0){
            cases.push_back({256,256,256,0,0}); // original
            cases.push_back({256,256,256,-1,0}); // original after real outer
        }else{
            // All eight arms use identical logical bytes at every step.
            for(size_t i=4;i<rows;++i){
                std::copy_n(tmp.p+(i%4)*p.stride,L,tmp.p+i*p.stride);
                std::copy_n(index+(i%4)*L,L,index+i*L);
                std::copy_n(key+(i%4)*(L/64),L/64,key+i*(L/64));
            }
        }
        for(int s:{4,256})for(int r:{4,256})for(int f:{4,256})ring(s,r,f);
    }else if(kind==2){
        for(int n:{4,16})for(int m=0;m<8;++m)cases.push_back({256,256,256,n,m});
        ring(256,256,256);
    }else if(kind==3){
        for(int s:{1,2,4,6,8,16,32,64,128,192,224,256})
            for(int r:{4,256})ring(s,r,256);
    }else std::abort();
    auto routes=p.stripedRoute;
    auto refresh=p.stripedRefresh;
    std::vector<PlanRows> setsOfRows(cases.size());
    for(size_t id=0;id<cases.size();++id){
        PlanRows& b=setsOfRows[id];b.c=cases[id];
        const auto [s,r,f,n,m]=b.c;
        for(size_t i=0;i<rows;++i){
            auto& d=b.d[i];
            d={tmp.p+i%s*p.stride,index+i%r*L,key+i%f*(L/64),
               tmp.p+std::min(i+1,rows-1)%s*p.stride};
            std::copy_n(d.data,L,copy.p+i*p.stride);
            std::copy_n(d.index,L,routes.data()+i*L);
            std::copy_n(d.key,L/64,refresh.data()+i*(L/64));
        }
        // Independently expand the inputs for the unmodified kernel.
        K::inner(copy.p,ref.p,routes.data(),refresh.data(),L,table);
        alignas(64) V state[4]{};
        if(n<=0)standard();
        else for(int i=0;i<256;i+=n)scanRows(b.d+i,out.p+i*L,state,b.d+i+n,L,table);
        require(std::equal(out.p,out.p+p.n,ref.p),"region control");
        b.digest=hash(ref.p,p.n);
        printf("case %zu %d %d %d %d %d %lu\n",id,s,r,f,n,m,b.digest);
    }
    std::vector<int> ids(cases.size());std::iota(ids.begin(),ids.end(),0);
    for(int pass=0;pass<passes;++pass)for(char code:groups){
        int e=code-'0';
        auto order=ids;
        if(pass&1)std::reverse(order.begin(),order.end());
        std::rotate(order.begin(),order.begin()+(seed+pass/2*5+e*3)%order.size(),order.end());
        Counters cnt(sets[e]);
        for(int id:order){
            auto& b=setsOfRows[id];auto [s,r,f,n,m]=b.c;
            for(int rep=-3;rep<reps;++rep){
                alignas(64) V state[4]{};
                u64 acc[4]{};
                if(n==-1){produce(in.p,N);outer();}
                for(int i=0;i<256;i+=(n>0?n:256)){
                    if(n>0&&n<256)prepare(b.d+i,n,m);
                    auto a=cnt.get();
                    if(n<=0)standard();
                    else scanRows(b.d+i,out.p+i*L,state,b.d+i+n,L,table);
                    auto z=cnt.get();
                    require(z.on-a.on==z.run-a.run,"multiplexed");
                    for(int j=0;j<4;++j)acc[j]+=z.v[j]-a.v[j];
                }
                if(rep>=0)printf("t %d %d %d %d %lu %lu %lu %lu\n",pass,e,id,rep,acc[0],acc[1],acc[2],acc[3]);
            }
            require(hash(out.p,p.n)==b.digest,"timed mismatch");
        }
    }
    puts("verified");
}
int main(int argc,char** argv){
    require(argc==6,"args");
    for(unsigned c=0;c<256;c++)mats[c]=c2::rs8AffineMatrix(c);
    initTable(table);
    table[19]=table[13]^_mm512_set1_epi64(c2::rs8AffineMatrix(1));
    run(atoi(argv[1]),atoi(argv[2]),atoi(argv[3]),atoi(argv[4]),argv[5]);
}
