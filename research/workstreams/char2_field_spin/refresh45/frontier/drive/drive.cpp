// Benchmark compiled kernels against the parent carry3 and the dense oracle.
#include "trial.inc"
using u64=uint64_t;
#include "counters.h"
using namespace raw;
#include "cases.inc"
using Clock=std::chrono::steady_clock;
struct Test:Fast{
    Buf<Rec> padded{(1<<20)+65536};
    Buf<U> a2{N},b2{N};
    Buf<uint16_t> route2{N},route4{N},route1{N};
    Test(int seed):Fast(4096,seed){
        for(int i=0;i<N;++i){
            int g=route.p[i];
            route1.p[i]=2*g;
            route2.p[i]=2*((g&~3)*2+(g&3));
            route4.p[i]=2*((g&~3)*4+(g&3));
            auto compact=[](U key){return uint16_t((key&255)|((key>>16)&65280));};
            reinterpret_cast<uint16_t*>(a2.p)[i]=compact(a.p[i]);
            reinterpret_cast<uint16_t*>(b2.p)[i]=compact(b.p[i]);
        }
    }
    template<class C,bool perf>
    PHASE double apply(Counters* c,u64 (*acc)[4]){
        alignas(64) V carry[16]{};
        Rec* scratch=C::pad?padded.p:tmp.p;
        auto A=C::ca?a2.p:a.p;
        auto D=C::cd?b2.p:b.p;
        auto idx=C::tile==8?indices.p:C::tile==4?route4.p:C::tile==2?route2.p:route1.p;
        auto clk=Clock::now();
        for(int side=0;side<2;++side){
            Sample s{},m{},e{};
            if constexpr(perf)s=c->get();
            alignas(64) V buf[256];
            for(int g=0;g<4096;g+=4){
                if(side)C::fft1(in.p+256*g,buf);
                else C::fft0(in.p+256*g,buf);
                C::emit(buf,A+(side*4096+g)*(256>>C::ca),scratch+C::tile*g,16*(8*4096+C::pad),fast.w+side*32);
            }
            _mm_sfence();
            if constexpr(perf)m=c->get();
            constexpr auto off=[](int j){return (j/8)*C::pad+j/C::tile*C::tile*4096+j%C::tile*4;};
            for(int j=0;j<256;j+=C::span){
                int o=(side*256+j)*4096;
                C::scan(scratch+off(j),out.p+o,D+(o>>C::cd),idx+o,4096,&fast.H[0][0][0],
                    carry,scratch+off((j+C::ahead)&255));
            }
            _mm_sfence();
            if constexpr(perf){
                e=c->get();
                if(e.run-s.run!=e.on-s.on)throw std::runtime_error("mux");
                for(int i=0;i<4;++i){
                    acc[0][i]+=m.v[i]-s.v[i];acc[1][i]+=e.v[i]-m.v[i];
                }
            }
        }
        return std::chrono::duration<double,std::milli>(Clock::now()-clk).count();
    }
    template<bool perf> double step(int id,Counters* c=nullptr,u64 (*acc)[4]=nullptr){
        switch(id){
#include "switch.inc"
        }
        std::abort();
    }
    void test(int seed,int n,int profile,bool dense){
        fill(0);
        go(1,false);
        if(dense)check(R,in.p,out.p,outer.p,route.p,d1.p,d2.p);
        memcpy(ref.p,out.p,N*16);
        for(int id=0;id<nc;++id){
            memset(out.p,0xaa,N*16);
            step<false>(id);
            if(memcmp(ref.p,out.p,N*16))throw std::runtime_error(names[id]);
        }
        printf("checked %d %d %d\n",seed,nc,dense);
        if(n<0){
            // Same input sequence per case. Tags compare the timed calls with
            // the original carry3. Keep the full comparisons above.
            unsigned tag[512];if(-n>512)std::abort();
            for(int i=0;i< -n;++i){fill(i);go(1,false);tag[i]=out.p[N-1].v[0];}
            for(int v=0;v<nc;++v){
                int id=(seed+v)%nc;
                for(int i=-6;i< -n;++i){
                    fill(i);
                    double ms=step<false>(id);
                    if(i>=0){
                        if(tag[i]!=out.p[N-1].v[0])throw std::runtime_error(names[id]);
                        printf("time %s %d %d %.6f\n",names[id],seed,i,ms);
                    }
                }
            }
        }
        if(n>0)for(int i=-4;i<n;i++){

            for(int j=0;j<nc;++j){
                int id=(10*nc+seed+i+(i&2?-j:j))%nc;
                fill(i);
                auto ms=step<false>(id);
                if(!j)memcpy(ref.p,out.p,N*16);
                else if(memcmp(ref.p,out.p,N*16))throw std::runtime_error(names[id]);
                if(i>=0)printf("time %s %d %d %.6f\n",names[id],seed,i,ms);
            }
        }
        if(profile)for(int set:{3,4,6,2,5,9,7,0}){
            if(profile==1&&set!=3&&set!=4&&set!=6)continue;
            Counters c(sets[set]);
            for(int i=-2;i<5;i++)for(int j=0;j<nc;++j){
                int id=(i+nc+j)%nc;
                fill(i);
                u64 acc[2][4]{};
                step<true>(id,&c,acc);
                if(i>=0)for(int part=0;part<2;++part)
                    printf("pmc %s %d %d %d %.4f %s %.5f %s %.5f %s %.5f\n",names[id],seed,part,i,acc[part][0]/1048576.,
                       sets[set][0].name,acc[part][1]/1048576.,sets[set][1].name,acc[part][2]/1048576.,sets[set][2].name,acc[part][3]/1048576.);
            }
        }
    }
};
int main(int argc,char** argv){
    setbuf(stdout,nullptr);
    for(int i=4;i<argc;++i){
        int seed=atoi(argv[i]);
        Test(seed).test(seed,atoi(argv[1]),atoi(argv[2]),atoi(argv[3]));
    }
}
