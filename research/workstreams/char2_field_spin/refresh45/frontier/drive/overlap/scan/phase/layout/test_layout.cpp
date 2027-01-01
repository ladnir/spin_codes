#include "trial.inc"
#include "layout.h"
using u64=uint64_t;
#include "counters.h"
using namespace raw;
struct Reference {
    static void pack(const uint16_t* route,uint16_t* dst){
        for(int i=0;i<2097152;i++)dst[i]=(route[i]/4)*64+(route[i]%4)*2;
    }
    template<bool side>
    static HOT void produce(const Rec* in,V* w,const U* key,Rec* dst,const Tw* t){
        phase_producer<side>(in,w,key,dst,t);
    }
    static constexpr auto scan=spread438;
    static constexpr int next=4;
};
#include "variants.h"
struct Test:Fast{
    Buf<Rec> scratch{4*360448};
    using Fast::Fast;
    template<class K>
    PHASE double run(Counters* c,u64 counts[2][4],bool setup){
        if(setup){K::pack(route.p,indices.p);return 0;}
        alignas(64) V workspace[256],carry[16]{};
        auto start=Clock::now();
        for(int side=0;side<2;side++){
            auto x=c->get();
            int off=side*1048576;
            if(side)K::template produce<true>(in.p,workspace,fast.producer+off,scratch.p,fast.w+32);
            else K::template produce<false>(in.p,workspace,fast.producer,scratch.p,fast.w);
            auto y=c->get();
            K::scan(scratch.p,out.p+off,fast.refresh+off,indices.p+off,4096,&fast.H[0][0][0],carry,scratch.p+K::next);
            if(side)_mm_sfence();
            auto z=c->get();
            if(z.run-x.run!=z.on-x.on)throw std::runtime_error("mux");
            for(int j=0;j<4;j++){
                counts[0][j]+=y.v[j]-x.v[j];
                counts[1][j]+=z.v[j]-y.v[j];
            }
        }
        return std::chrono::duration<double,std::milli>(Clock::now()-start).count();
    }
    double call(int id,Counters* c,u64 counts[2][4],bool setup=false){
        switch(id){
#include "cases.inc"
        }
        std::abort();
    }
    void test(int seed,int n,const char* events){
        unsigned tags[128];
        if(n>128)std::abort();
        for(int i=0;i<n;i++){
            fill(i);
            encode_phase(fast,in.p,tmp.p,ref.p);
            tags[i]=ref.p[N-1].v[0];
        }
        for(int j=0;j<nc;j++){
            int id=(seed+j)%nc;
            call(id,nullptr,nullptr,true);
            for(auto set=events;*set;set++){
                auto e=sets[*set-'0'];
                Counters c(e);
                for(int i=-5;i<n;i++){
                    if(i!=-5)fill(i);
                    else memset(out.p,0xaa,N*16);
                    u64 v[2][4]{};
                    double t=call(id,&c,v);
                    if(i==-5&&memcmp(ref.p,out.p,N*16))throw std::runtime_error(names[id]);
                    if(i<0)continue;
                    if(tags[i]!=out.p[N-1].v[0])throw std::runtime_error(names[id]);
                    printf("time %s %d %d %.6f\n",names[id],seed,i,t);
                    for(int p=0;p<2;p++)
                        printf("pmc %s %d %d %d %.5f %s %.5f %s %.5f %s %.5f\n",names[id],seed,p,i,v[p][0]/1048576.,
                          e[0].name,v[p][1]/1048576.,e[1].name,v[p][2]/1048576.,e[2].name,v[p][3]/1048576.);
                }
            }
        }
    }
};
int main(int argc,char**argv){
    setbuf(stdout,nullptr);
    for(int i=3;i<argc;i++){
        int s=atoi(argv[i]);Test(4096,s).test(s,atoi(argv[1]),argv[2]);
    }
}
