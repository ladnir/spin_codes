#include "kernels.h"
#include "oracle.h"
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
    Buf<Key> a,b;
    Buf<U> outer,d1,d2;
    Buf<uint16_t> route,packed;
    Plan(int groups,int seed):R(groups),N(R*512),in(N/2),tmp(N/2),out(N),ref(N),
        a(N),b(N),outer(N),d1(N/2),d2(N/2),route(N),packed(N){
        std::mt19937 rng(seed);
        auto key=[&](){U v;do{v=rng();}while(!v);return v;};
        for(int i=0;i<N;++i){
            int g=i%R,r=i/R;
            int at=(r/256)*256*R+(g/4)*1024+(r%256)*4+(g%4);
            a.p[at]=t.key(outer.p[i]=key());
        }
        for(int i=0;i<N/2;++i){
            int j=i/64*128+(i%64)/8*8+(i&1)*4+(i%8)/2;
            b.p[j]=t.key(d1.p[i]=key());b.p[j+64]=t.key(d2.p[i]=key());
        }
        for(int i=0;i<N;i+=R){
            auto r=route.p+i;
            std::iota(r,r+R,0);
            std::shuffle(r,r+R,rng);
            for(int j=0;j<R;++j)packed.p[i+j]=(r[j]&~3)*tile+(r[j]&3);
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
    template<bool nt,bool os,int pf,bool split> double run(){
        alignas(64) V carry[16]{};
        double part=0.;
        for(int side=0;side<2;++side){
            int o=side*N/2;
            Clock::time_point st;
            if constexpr(split)st=Clock::now();
            produce<nt>(in.p,tmp.p,a.p+o,R,t,128*side);
            _mm_sfence();
            if constexpr(split)part+=std::chrono::duration<double,std::milli>(Clock::now()-st).count();
            scan<os,pf>(tmp.p,out.p+o,b.p+o,packed.p+o,R,t,carry);
        }
        _mm_sfence();
        return part;
    }
    template<bool split> double execute(int id){
        switch(id){
            case 0:return run<false,true,0,split>();
            case 1:return run<true,true,0,split>();
            case 2:return run<true,true,128,split>();
            case 3:return run<false,true,128,split>();
            default:throw std::logic_error("variant");
        }
    }
    void check(){
        fill(0);
        execute<false>(0);
        oracle(R,in.p,out.p,outer.p,route.p,d1.p,d2.p);
        memcpy(ref.p,out.p,N*16);
        for(int id=0;id<4;++id){
            memset(out.p,0xa5,N*16);
            execute<false>(id);
            if(memcmp(ref.p,out.p,N*16))throw std::logic_error("variant mismatch");
        }
        printf("dense-pass R=%d bytes=%d variants=4\n",R,N*16);
    }
    void bench(int seed,int n){
        for(int split=0;split<2;++split){
            for(int i=-6;i<n;++i)for(int j=0;j<4;++j){
                int id=((i+seed+4)+j*(i&1?3:1))%4;
                fill(i);
                auto st=Clock::now();
                double outertime=split?execute<true>(id):execute<false>(id);
                double ms=std::chrono::duration<double,std::milli>(Clock::now()-st).count();
                if(j==0)memcpy(ref.p,out.p,N*16);
                else if(memcmp(ref.p,out.p,N*16))throw std::logic_error("timing mismatch");
                if(i>=0)printf("run %d %d %d %d %.6f %.6f %08x\n",seed,split,i,id,ms,outertime,out.p[N-1].v[0]);
            }
        }
    }
};
}
int main(int argc,char** argv){
    setbuf(stdout,nullptr);
    try {
        if(argc==1){raw::Plan(128,577).check();raw::Plan(256,1297).check();return 0;}
        int n=std::stoi(argv[1]);
        for(int seed:{113,271,577}){
            if(argc>2 && seed!=std::stoi(argv[2])) continue;
            raw::Plan p(4096,seed);
            p.check();
            if(n>0)p.bench(seed,n);
        }
    }catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}
}
