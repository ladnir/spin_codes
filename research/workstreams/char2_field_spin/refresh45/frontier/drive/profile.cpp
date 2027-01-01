#include "trial.inc"
#include "fast438.h"
using u64=uint64_t;
#include "counters.h"
using namespace raw;
struct Profile:Fast {
    explicit Profile(int seed):Fast(4096,seed){}
    template<bool tuned>
    PHASE void measure(Counters& c,u64 (&counts)[2][4]){
        alignas(64) V workspace[256],carry[16]{};
        for(int side=0;side<2;side++){
            auto start=c.get();
            if constexpr(tuned){
                for(int g=0;g<4096;g+=4){
                    if(side)drive_fft128(in.p+256*g,workspace);
                    else drive_fft0(in.p+256*g,workspace);
                    drive_emit(workspace,fast.producer+256*(side*4096+g),tmp.p+8*g,128*4096,fast.w+32*side);
                }
            }else{
                fast.expand(in.p,tmp.p,side);
                _mm_sfence();
            }
            auto middle=c.get();
            int first=side*256*4096;
            if constexpr(tuned){
                drive_scan(tmp.p,out.p+first,fast.refresh+first,fast.index+first,4096,&fast.H[0][0][0],carry,tmp.p+4);
            }else for(int j=0;j<256;++j){
                int off=first+j*4096;
                carry3(tmp.p+base(j,4096),out.p+off,fast.refresh+off,fast.index+off,4096,
                       &fast.H[0][0][0],carry,tmp.p+base((j+1)&255,4096));
            }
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
        go(1,false);
        memcpy(ref.p,out.p,N*16);
        for(int set:{2,3,4,6,9}){
            Counters c(sets[set]);
            for(int rep=-3;rep<11;++rep)for(int v=0;v<2;++v){
                int id=v^(rep&1);
                fill(rep);
                u64 acc[2][4]{};
                if(id)measure<true>(c,acc);else measure<false>(c,acc);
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
