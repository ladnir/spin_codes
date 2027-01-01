#include "trial.inc"
#include "mixed.h"
using u64=uint64_t;
#include "counters.h"
using namespace raw;
using Clock=std::chrono::steady_clock;
#include "variants.h"
struct Trial: Fast {
    using Fast::Fast;
    template<Hand* scan, bool pmc>
    PHASE double encode(Counters* c,u64 acc[2][4]){
        alignas(64) V w[256],carry[16]{};
        auto clk=Clock::now();
        for(int side=0;side<2;++side){
            Sample x{},y{};
            int off=side*1048576;
            if constexpr(pmc)x=c->get();
            if(side)mixed_producer<true>(in.p,w,fast.producer+off,tmp.p,fast.w+32);
            else mixed_producer<false>(in.p,w,fast.producer,tmp.p,fast.w);
            if constexpr(pmc)y=c->get();
            scan(tmp.p,out.p+off,fast.refresh+off,fast.index+off,4096,&fast.H[0][0][0],carry,tmp.p+4);
            if(side)_mm_sfence();
            if constexpr(pmc){
                auto z=c->get();
                if(z.run-x.run!=z.on-x.on)std::abort();
                for(int j=0;j<4;j++){
                    acc[0][j]+=y.v[j]-x.v[j];
                    acc[1][j]+=z.v[j]-y.v[j];
                }
            }
        }
        return std::chrono::duration<double,std::milli>(Clock::now()-clk).count();
    }
    template<bool pmc=false> double call(int id,Counters* c=nullptr,u64 acc[2][4]=nullptr){
        switch(id){
#include "cases.inc"
        }
        std::abort();
    }
    void test(int seed,int n,int profile){
        unsigned tags[128];if(n>128)std::abort();
        for(int i=0;i<n;i++){
            fill(i);encode_mixed(fast,in.p,tmp.p,ref.p);
            tags[i]=ref.p[N-1].v[0];
            if(i>1)continue;
            for(int k=0;k<nc;k++){
                memset(out.p,0x55,N*16);
                call(k);
                if(!diagnostic[k]&&memcmp(ref.p,out.p,N*16))throw std::runtime_error(names[k]);
            }
        }
        printf("checked %d %d\n",seed,nc);
        int set_id=profile>=3?profile-3:0;
        if(set_id>=10)std::abort();
        {
        Counters timed(sets[set_id]);
        for(int k=0;k<nc;k++){
            int id=(seed+k)%nc;
            for(int i=-6;i<n;i++){
                fill(i);
                u64 acc[2][4]{};
                double t=profile>=3?call<true>(id,&timed,acc):call(id);
                if(profile>=3 && i>=0)for(int part=0;part<2;++part)
                    printf("pmc %s %d %d %d %.5f %s %.5f %s %.5f %s %.5f\n",names[id],seed,part,i,acc[part][0]/1048576.,
                        sets[set_id][0].name,acc[part][1]/1048576.,sets[set_id][1].name,acc[part][2]/1048576.,sets[set_id][2].name,acc[part][3]/1048576.);
                if(i>=0){
                    if(!diagnostic[id]&&tags[i]!=out.p[N-1].v[0])throw std::runtime_error(names[id]);
                    printf("time %s %d %d %.6f\n",names[id],seed,i,t);
                }
            }
        }
        }
        if(!profile||profile>=3)return;
        for(int set:{3,4,5,6,2,9}){
            if(profile==1&&set!=3&&set!=4)continue;
            Counters c(sets[set]);
            for(int i=-2;i<6;++i)for(int k=0;k<nc;k++){
                int id=(seed+k+i)%nc;
                fill(i);u64 acc[2][4]{};
                call<true>(id,&c,acc);
                if(i>=0)for(int part=0;part<2;++part)
                    printf("pmc %s %d %d %d %.5f %s %.5f %s %.5f %s %.5f\n",names[id],seed,part,i,acc[part][0]/1048576.,
                        sets[set][0].name,acc[part][1]/1048576.,sets[set][1].name,acc[part][2]/1048576.,sets[set][2].name,acc[part][3]/1048576.);
            }
        }
    }
};
int main(int argc,char**argv){
    setbuf(stdout,nullptr);
    for(int i=3;i<argc;i++){
        int s=atoi(argv[i]);
        Trial(4096,s).test(s,atoi(argv[1]),atoi(argv[2]));
    }
}
