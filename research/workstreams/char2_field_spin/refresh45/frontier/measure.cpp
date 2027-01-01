#include "dense.h"
#include <sys/mman.h>
#include <numeric>
namespace raw {
template<class T> struct Buf {
    T *p;
    Buf(int n):p(nullptr){
        size_t bytes=(n*sizeof(T)+2097151)&~size_t(2097151);
        p=(T*)aligned_alloc(2097152,bytes);
        if(!p)throw std::bad_alloc();
        madvise(p,bytes,MADV_HUGEPAGE);
        memset(p,0,bytes);
    }
    ~Buf(){free(p);}
    Buf(const Buf&)=delete;
};
struct Plan {
    int R,N;
    Tables t;
    Buf<Rec> in,tmp,out,ref;
    Buf<U> outer,d1,d2,a,b;
    Buf<uint16_t> route,indices;
    Plan(int groups,int seed):R(groups),N(R*O),in(N/2),tmp(N/2),out(N),ref(N),
        outer(N),d1(N/2),d2(N/2),a(N),b(N),route(N),indices(N){
        std::mt19937 rng(seed);
        auto key=[&](){U v;do{v=rng()&65535u;}while(!v);return v;};
        for(int i=0;i<N;++i)outer.p[i]=key();
        for(int i=0;i<N/2;++i){d1.p[i]=key();d2.p[i]=key();}
        for(int i=0;i<N;i+=R){
            auto r=route.p+i;
            std::iota(r,r+R,0);
            std::shuffle(r,r+R,rng);
        }
    }
    void fill(int rep){
        std::mt19937_64 rng(13001+rep);
        for(int i=0;i<N/2;++i){
            uint64_t x[2]={rng(),rng()};
            memcpy(in.p+i,x,16);
        }
    }
    using Clock=std::chrono::steady_clock;
};
struct Fast:Plan {
    Packed16 fast;
    Fast(int groups,int seed):Plan(groups,seed),fast(R,t,outer.p,d1.p,d2.p,route.p,a.p,b.p,indices.p){}
    static constexpr int count=3;
    template<bool split> double dispatch(int i){
        switch(i){
            case 0:return fast.encode<carry2,split>(in.p,tmp.p,out.p);
            case 1:return fast.encode<carry3,split>(in.p,tmp.p,out.p);
            case 2:return fast.encode<carry0,split>(in.p,tmp.p,out.p);
        }
        std::abort();
    }
    double go(int i,bool split){return split?dispatch<true>(i):dispatch<false>(i);}
    void trial(int seed,int reps,bool dense){
        fill(0);
        go(0,false);
        if(dense)check(R,in.p,out.p,outer.p,route.p,d1.p,d2.p);
        memcpy(ref.p,out.p,size_t(N)*16);
        for(int j=0;j<count;j++){
            memset(out.p,0x55,size_t(N)*16);
            go(j,false);
            for(int i=0;i<N;++i)if(memcmp(ref.p+i,out.p+i,16)){
                fprintf(stderr,"id%d miscompare %d, %x vs %x\n",j,i,out.p[i].v[0],ref.p[i].v[0]);exit(1);
            }
        }
        printf("checked %d %d %d %d\n",seed,R,count,dense);
        if(!reps)return;
        for(int split=0;split<2;++split)for(int i=-6;i<reps;++i){
            for(int j=0;j<count;++j){
                int id=(count*10+i+seed+(i&2?-j:j))%count;
                fill(i);
                auto start=Clock::now();
                double part=go(id,split);
                double ms=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
                if(!j)memcpy(ref.p,out.p,size_t(N)*16);
                else if(memcmp(ref.p,out.p,size_t(N)*16))throw std::logic_error("timed mismatch");
                if(i>=0)printf("sample %d %d %d %d %.6f %.6f %08x\n",seed,split,i,id,ms,part,out.p[N-1].v[0]);
            }
        }
    }
};
}
int main(int argc,char**argv){
    setbuf(stdout,nullptr);
    raw::Fast(256,113).trial(113,0,true);
    int reps=argc>1?atoi(argv[1]):0;
    if(argc>2&&atoi(argv[2])>0){raw::Fast(atoi(argv[2]),113).trial(113,reps,false);return 0;}
    if(reps) for(int seed:{113,271,577}){
        raw::Fast((1<<21)/raw::O,seed).trial(seed,reps,argc>2);
        if(argc<3)break;
    }
}
