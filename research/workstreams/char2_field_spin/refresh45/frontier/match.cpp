// Compile once per scan geometry. Each TU has private names for its assembly.
#ifdef SCAN
#include "trial.inc"
namespace raw {
static Fast* plan;
extern "C" void setup(int seed) {
    delete plan;
    plan=seed?new Fast(4096,seed):nullptr;
}
extern "C" double measure(int rep, unsigned *tag) {
    plan->fill(rep);
    auto start=std::chrono::steady_clock::now();
    plan->dispatch<false>(ID);
    double ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
    *tag=plan->out.p[plan->N-1].v[0];
    return ms;
}
}
#else
#include "gf37.cpp"
#include <cstdio>
#include <random>
extern "C" {
void setup32(int);
void setup64(int);
void setup45(int);
double measure32(int,unsigned*);
double measure64(int,unsigned*);
double measure45(int,unsigned*);
}
int main(){
    setbuf(stdout,nullptr);
    for(int round=0;round<2;++round)for(int ix=0;ix<3;++ix){
        constexpr int seeds[]={113,271,577};
        int seed=seeds[round?2-ix:ix];
        if(round){setup45(seed);setup64(seed);setup32(seed);}
        else{setup32(seed);setup64(seed);setup45(seed);}
        auto p=gf37_new(1<<20,seed);
        if(!p)return 1;
        Work w(*p);
        for(int t=0;t<160;++t){
            const bool burst=std::getenv("BURST")!=nullptr;
            int i=(burst?t%40:t/4)-8;
            int j=burst?t/40:t%4;
            int id=burst?(ix+(round?7-j:j))%4:(i+seed+12+((round^(i>>2))&1?-j:j))%4;
            double ms;
            unsigned tag;
            if(id==0){
                std::mt19937_64 rng(13001+i);
                for(size_t n=0;n<p->k;n++){
                    uint64_t x[2]={rng(),rng()};
                    memcpy(w.input.p+n,x,16);
                }
                auto start=std::chrono::steady_clock::now();
                run(*p,w.input.p,w.tmp.p,w.encoded.p);
                ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
                memcpy(&tag,w.encoded.p+p->n-1,4);
            }else if(id==1)ms=measure32(i,&tag);
            else if(id==2)ms=measure64(i,&tag);
            else ms=measure45(i,&tag);
            if(i>=0)printf("%d %d %d %d %.6f %08x\n",round,seed,i,id,ms,tag);
        }
        gf37_delete(p);
        setup32(0);setup64(0);setup45(0);
    }
}
#endif
