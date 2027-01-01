#include "trial.inc"
#include "refresh.h"
using u64=uint64_t;
#include "counters.h"
using namespace raw;
struct Profile:Fast {
    Buf<uint16_t> offsets{2097152};
    Rotated16 rotated{t,outer.p,d1.p,d2.p,route.p,a.p,b.p,offsets.p};
    explicit Profile(int seed):Fast(4096,seed){}
    template<bool tuned>
    PHASE void measure(Counters& c,u64 (&counts)[2][4]){
        alignas(64) V workspace[256],carry[16]{};
        for(int side=0;side<2;side++){
            auto start=c.get();
            if(side)(batch_producer<true>)(in.p,workspace,fast.producer+1048576,tmp.p,fast.w+32);
            else (batch_producer<false>)(in.p,workspace,fast.producer,tmp.p,fast.w);
            auto middle=c.get();
            int first=side*256*4096;
            (tuned?refresh_scan:diag_scan)(tmp.p,out.p+first,fast.refresh+first,offsets.p+first,4096,&fast.H[0][0][0],carry,tmp.p+4);
            if(side)_mm_sfence();
            auto end=c.get();
            if(end.run-start.run!=end.on-start.on)throw std::runtime_error("mux");
            for(int i=0;i<4;i++){
               counts[0][i]+=middle.v[i]-start.v[i];
               counts[1][i]+=end.v[i]-middle.v[i];
            }
        }
    }
    void profile(int seed){
        fill(0);
        encode_diag(rotated,in.p,tmp.p,out.p);
        memcpy(ref.p,out.p,N*16);
        for(int set:{0,1,2,3,4,5,6,7,8,9}){
            Counters c(sets[set]);
            for(int rep=-3;rep<11;++rep)for(int v=0;v<2;++v){
               int id=v^(rep&1);
               fill(rep);
               u64 acc[2][4]{};
               auto begin=Clock::now();
               if(id)measure<true>(c,acc);else measure<false>(c,acc);
               auto elapsed=std::chrono::duration<double,std::milli>(Clock::now()-begin).count();
               if(rep>=0)printf("time %s %d %d %.6f\n",id?"fast":"parent",seed,rep,elapsed);
               if(!rep && memcmp(out.p,ref.p,N*16))throw std::logic_error("profile mismatch");
               if(rep>=0)for(int part=0;part<2;++part)
                   printf("pmc %s %d %d %d %.4f %s %.5f %s %.5f %s %.5f\n",id?"fast":"parent",seed,part,rep,acc[part][0]/1048576.,
                       sets[set][0].name,acc[part][1]/1048576.,sets[set][1].name,acc[part][2]/1048576.,sets[set][2].name,acc[part][3]/1048576.);
            }
        }
    }
};
int main(){
    for(int seed:{113,271,577})Profile(seed).profile(seed);
}
