#include "trial.inc"
#include "quick.h"
#include <sys/resource.h>
using u64=uint64_t;
#include "counters.h"
using namespace raw;
// The four samples cover P0, S0, P1, S1. Time the read syscalls
// separately. Attribute the residual to the boundary, not to the scan.
constexpr E tail_events[][3]={
 {{"storeq",0x4ae},{"loadq",0x2ae},{"miss",0x864}},
 {{"storeq",0x4ae},{"ccx",0x244},{"dram",0x4844}},
 {{"storeq",0x4ae},{"instr",0xc0},{"dram_demand",0x0843}},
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
struct Run:Fast {
    Buf<uint16_t> offsets{2097152};
    Rotated16 plan{t,outer.p,d1.p,d2.p,route.p,a.p,b.p,offsets.p};
    using Fast::Fast;
    template<bool pmc> PHASE u64 call(Trace& z,Counters& c){
        auto begin=Trace::now();
        if constexpr(pmc){
            alignas(64) V w[256],carry[16]{};
            const auto& p=plan.plan;
            z.mark(0,c);
            for(int side=0;side<2;side++){
                int off=side*1048576;
                if(side)produce_quick<true,quick_1>(in.p,w,p.producer+off,tmp.p,p.w+32);
                else produce_quick<false,quick_0>(in.p,w,p.producer,tmp.p,p.w);
                z.mark(2*side+1,c);
                refresh_scan(tmp.p,out.p+off,p.refresh+off,p.index+off,4096,&p.H[0][0][0],carry,tmp.p+4);
                if(side)_mm_sfence();
                z.mark(2*side+2,c);
            }
        }else encode_quick(plan,in.p,tmp.p,out.p);
        return Trace::now()-begin;
    }
    void change(int seed){
        std::mt19937 rng(seed);
        auto key=[&](){U v;do{v=rng()&65535u;}while(!v);return v;};
        for(int i=0;i<N;++i)outer.p[i]=key();
        for(int i=0;i<N/2;++i){d1.p[i]=key();d2.p[i]=key();}
        for(int i=0;i<N;i+=R){
            auto r=route.p+i;
            std::iota(r,r+R,0);
            std::shuffle(r,r+R,rng);
        }
        plan=Rotated16{t,outer.p,d1.p,d2.p,route.p,a.p,b.p,offsets.p};
    }
    void backing(int id,const char* phase){
        struct Region{const char* name;void* p;unsigned mb;};
        Region regions[]={{"input",in.p,16},{"scratch",tmp.p,16},{"out",out.p,32},{"ref",ref.p,32},
            {"outer",outer.p,8},{"d1",d1.p,4},{"d2",d2.p,4},{"producer",a.p,8},{"refresh",b.p,8},
            {"route",route.p,4},{"indices",indices.p,4},{"offsets",offsets.p,4}};
        FILE* f=fopen("/proc/self/smaps","r");
        if(!f)std::abort();
        unsigned long lo=0,hi=0,kb=0;
        char line[512];
        fprintf(stderr,"%d %s",id,phase);
        int found=0;
        while(fgets(line,sizeof line,f)){
            unsigned long left,right;
            if(sscanf(line,"%lx-%lx",&left,&right)==2){lo=left;hi=right;}
            if(sscanf(line,"AnonHugePages: %lu kB",&kb)!=1)continue;
            for(auto r:regions){
                auto begin=(uintptr_t)r.p,end=begin+(r.mb<<20);
                if(begin<hi && end>lo){
                    fprintf(stderr," %s=%lu/%lu",r.name,kb,(hi-lo)/1024);
                    found++;
                }
            }
        }
        fprintf(stderr,"\n");
        if(found<12)std::abort();
        fclose(f);
    }
    void split(void* p){
        // Discard and refault only whole pages of benchmark-owned buffers.
        // Inputs are refilled and keys are rebuilt before the next call.
        constexpr int size=4<<20;
        if(madvise(p,size,MADV_NOHUGEPAGE)||madvise(p,size,MADV_DONTNEED))std::abort();
        memset(p,0,size);
    }
    void restore(void* p,int size){
        if(madvise(p,size,MADV_HUGEPAGE)||madvise(p,size,25 /* MADV_COLLAPSE */)){
            perror("collapse");
            std::abort();
        }
    }
    void promote(){
        restore(in.p,16<<20);restore(tmp.p,16<<20);restore(out.p,32<<20);
        restore(a.p,8<<20);restore(b.p,8<<20);restore(offsets.p,4<<20);
    }
    void test(int seed,int id,int n,const char* groups){
        fill(0);
        encode_quick(plan,in.p,tmp.p,out.p);
        check(R,in.p,out.p,outer.p,route.p,d1.p,d2.p);
        unsigned tags[32];
        for(int i=31;i>=0;i--){
            fill(i);
            encode_refresh(plan,in.p,tmp.p,ref.p);
            tags[i]=ref.p[N-1].v[0];
        }
        Trace z{};
        {Counters pre(tail_events[0]);
        call<true>(z,pre);
        if(memcmp(ref.p,out.p,N*16))std::abort();
        call<false>(z,pre);
        if(memcmp(ref.p,out.p,N*16))std::abort();
        }
        backing(id,"begin");
        for(auto g=groups;*g;g++){
            int mode=*g-'0';
            auto p=tail_events[mode%6];
            Counters c(p);
            bool shock=mode==7;
            for(int rep=-8;rep<n;rep++){
                int i=shock?0:(rep+32)%32;
                fill(i);
                bool perturb=shock&&rep>=0&&rep%8==0;
                if(perturb && memcmp(ref.p,out.p,N*16))std::abort();
                rusage r{},s{};
                getrusage(RUSAGE_THREAD,&r);
                auto elapsed=mode==9?call<false>(z,c):call<true>(z,c);
                getrusage(RUSAGE_THREAD,&s);
                if(tags[i]!=out.p[N-1].v[0])std::abort();
                if(rep<0)continue;
                printf("%d %d %d %d %lu %ld %ld",id,seed,mode,rep,elapsed,s.ru_nivcsw-r.ru_nivcsw,s.ru_minflt-r.ru_minflt);
                if(mode!=9)z.print();
                puts("");
            }
        }
    }
};
int main(int argc,char**argv){
    for(int i=3;i<argc;i++){
        int seed=atoi(argv[i]);
        Run one(4096,seed);
        for(int j=0;j<5;j++){
            int id=5*(i-3)+j;
            int mode=(i%2==0||!j)?j:5-j;
            if(mode)one.promote();
            if(mode==2)one.split(one.tmp.p);
            if(mode==3)one.split(one.in.p);
            if(mode==4)one.split(one.a.p);
            fprintf(stderr,"%d mode%d\n",id,mode);
            one.change(seed);
            one.test(seed,id,atoi(argv[1]),argv[2]);
            one.backing(id,"end");
        }
    }
}
