#include "trial.inc"
#include "fast438.h"
using u64=uint64_t;
#include "counters.h"
using namespace raw;
struct Split: Fast {
    using Fast::Fast;
    // Modes 1..4 isolate a stage. The terminal sources stay in a hot tile.
    template<int mode> PHASE void run(Counters& c,u64 (&acc)[2][4]){
        alignas(64) V buf[256],carry[16]{};
        for(int side=0;side<2;++side){
            int off=side*1048576;
            if constexpr(mode>=2)drive_fft0(in.p,buf);
            auto a=c.get();
            for(int g=0;g<4096;g+=4){
                if constexpr(mode<=1){
                    if(side)drive_fft128(in.p+256*g,buf);
                    else drive_fft0(in.p+256*g,buf);
                }
                if constexpr(mode!=1)drive_emit(buf,fast.producer+off+(mode==3||mode==5?0:256*g),
                    tmp.p+(mode>=4?0:8*g),mode>=4?512:524288,fast.w+side*32);
            }
            auto b=c.get();
            if(b.on-a.on!=b.run-a.run)std::abort();
            for(int k=0;k<4;++k)acc[side][k]=b.v[k]-a.v[k];
            if constexpr(mode==0)drive_scan(tmp.p,out.p+off,fast.refresh+off,fast.index+off,R,&fast.H[0][0][0],carry,tmp.p+4);
        }
        _mm_sfence();
    }
    void test(){
        fill(0);encode438(fast,in.p,tmp.p,ref.p);
        const char* label[]={"combined","fft","emit","hot_keys","hot_dst","both_hot"};
        for(int set:{2,3,4,6,9,5}){
            Counters c(sets[set]);
            for(int rep=-3;rep<13;++rep)for(int j=0;j<6;++j){
                int id=(j+rep+6)%6;
                fill(rep);
                u64 acc[2][4]{};
                switch(id){
#define ONE(i) case i: run<i>(c,acc);break
                    ONE(0);ONE(1);ONE(2);ONE(3);ONE(4);ONE(5);
#undef ONE
                }
                if(id==0&&rep==0&&memcmp(out.p,ref.p,16*N))std::abort();
                if(rep>=0)for(int i=0;i<2;i++)
                    printf("pmc %s 113 %d %d %.5f %s %.5f %s %.5f %s %.5f\n",label[id],i,rep,acc[i][0]/524288.,
                        sets[set][0].name,acc[i][1]/524288.,sets[set][1].name,acc[i][2]/524288.,sets[set][2].name,acc[i][3]/524288.);
            }
        }
    }
};
int main(){Split(4096,113).test();}
