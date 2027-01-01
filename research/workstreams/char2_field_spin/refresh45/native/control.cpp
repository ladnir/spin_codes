#include "gf37.cpp"
#include <cstdio>
#include <random>
int main(){
    for(unsigned seed:{113,271,577}){
        auto p=gf37_new(1<<20,seed);
        if(!p)return 1;
        Work w(*p);
        for(int rep=-6;rep<23;rep++){
            std::mt19937_64 rng(13001+rep);
            for(size_t i=0;i<p->k;i++){
                uint64_t x[2]={rng(),rng()};
                memcpy(w.input.p+i,x,16);
            }
            auto start=std::chrono::steady_clock::now();
            run(*p,w.input.p,w.tmp.p,w.encoded.p);
            auto ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
            uint32_t tag;
            memcpy(&tag,w.encoded.p+p->n-1,4);
            if(rep>=0)printf("%u %d %.6f %08x\n",seed,rep,ms,tag);
        }
        gf37_delete(p);
    }
}
