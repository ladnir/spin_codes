#include "trial.inc"
#include "refresh.h"
#include <sys/resource.h>
using u64=uint64_t;
#include "counters.h"
using namespace raw;
// The four samples cover P0, S0, P1, S1. Time the read syscalls
// separately. Attribute the residual to the boundary, not to the scan.
constexpr E tail_events[][3]={
 {{"storeq",0x4ae},{"loadq",0x2ae},{"l2",0x144}},
 {{"miss",0x864},{"ccx",0x244},{"dram",0x4844}},
 {{"fpreg",0x20ae},{"fpsched",0x40ae},{"backend",0x100001ea0}},
 {{"dtlb",0xff45},{"walk",0xf045},{"demand",0x0843}},
 {{"instr",0xc0},{"front",0x1000001a0},{"retire",0x20af}},
 {{"swpending",0x252},{"swL1",0x152},{"mab",0x5f}}
};
struct Trace{
    Sample s[5];
    u64 before[5],after[5];
    static inline u64 now(){return std::chrono::duration_cast<std::chrono::nanoseconds>(Plan::Clock::now().time_since_epoch()).count();}
    inline void mark(int i,Counters& c){
        before[i]=now();
        s[i]=c.get();
        after[i]=now();
    }
    void print(){
        if(s[4].run-s[0].run!=s[4].on-s[0].on)std::abort();
        for(int j=0;j<4;j++){
            printf(" %lu",before[j+1]-after[j]);
            for(int k=0;k<4;k++)printf(" %lu",s[j+1].v[k]-s[j].v[k]);
        }
    }
};
#include "variants.h"
template<bool side,TileBatch* batch>
HOT void produce(const Rec* in,V* w,const U* key,Rec* dst,const Tw* t){
    constexpr auto top=side?drive_fft128:drive_fft0;

    top(in,w);
    for(int b=0;b<1024;b+=128){
        const long shift=64*((3*(b/128))&7);
        int stop=std::min(b+128,1022);
        batch(in+1024*(b+1),w,w,key+1024*b,dst+32*b,t,shift,in+1024*(stop+1));
    }
    rot_end(w,key+1024*1022,dst+32*1022,524288,t);
    top(in+1024*1023,w);
    rot_end(w,key+1024*1023,dst+32*1023,524288,t);
}


struct Trial:Fast{
    Rotated16 plan{t,outer.p,d1.p,d2.p,route.p,a.p,b.p,indices.p};
    using Fast::Fast;
    template<TileBatch* A,TileBatch* B>
    PHASE u64 bench(Trace& z,Counters& c){
        alignas(64) V w[256],carry[16]{};
        const auto& p=plan.plan;
        z.mark(0,c);
        for(int side=0;side<2;side++){
            int off=side*1048576;
            if(side)produce<true,B>(in.p,w,p.producer+off,tmp.p,p.w+32);
            else produce<false,A>(in.p,w,p.producer,tmp.p,p.w);
            z.mark(2*side+1,c);
            refresh_scan(tmp.p,out.p+off,p.refresh+off,p.index+off,4096,&p.H[0][0][0],carry,tmp.p+4);
            if(side)_mm_sfence();
            z.mark(2*side+2,c);
        }
        return z.before[4]-z.after[0];
    }
    u64 one(int i,Trace& z,Counters& c){
        switch(i){
#include "cases.inc"
        }
        std::abort();
    }
    void run(int seed,int n,int g){
        unsigned tags[32];
        for(int i=31;i>=0;--i){
            fill(i);
            encode_refresh(plan,in.p,tmp.p,ref.p);
            tags[i]=ref.p[N-1].v[0];
        }
        Trace z{};
        Counters c(tail_events[g]);
        for(int i=0;i<nc;i++){
            memset(out.p,0xaa,N*16);
            one(i,z,c);
            if(memcmp(ref.p,out.p,N*16))throw std::logic_error(names[i]);
        }
        for(int j=0;j<nc;j++){
            int id=(j+seed)%nc;
            for(int r=-6;r<n;r++){
                int k=(r+32)%32;
                fill(k);
                u64 v=one(id,z,c);
                if(tags[k]!=out.p[N-1].v[0])std::abort();
                if(r>=0){
                    printf("%d %d %d %d %lu 0 0",id,seed,g,r,v);
                    z.print();
                    puts("");
                }
            }
        }
    }
};
int main(int argc,char**argv){
    for(int i=3;i<argc;i++){
        int seed=atoi(argv[i]);
        Trial(4096,seed).run(seed,atoi(argv[1]),atoi(argv[2]));
    }
}
