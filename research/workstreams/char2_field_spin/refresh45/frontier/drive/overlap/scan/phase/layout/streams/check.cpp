#include "trial.inc"
#include "batch.h"
namespace raw {
template<class T> struct Guard {
    size_t len;
    T* p;
    Guard(const T* data,size_t n):len(n*sizeof(T)){
        auto x=mmap(nullptr,len+8192,PROT_NONE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);
        if(x==MAP_FAILED)std::abort();
        p=reinterpret_cast<T*>(static_cast<char*>(x)+4096);
        if(mprotect(p,len,PROT_READ|PROT_WRITE))std::abort();
        if(data){
            memcpy(p,data,len);
            if(mprotect(p,len,PROT_READ))std::abort();
        }
    }
    ~Guard(){munmap(reinterpret_cast<char*>(p)-4096,len+8192);}
    Guard(const Guard&)=delete;
};
struct Compare:Fast {
    Buf<uint16_t> offsets{2097152};
    Rotated16 rotated{t,outer.p,d1.p,d2.p,route.p,a.p,b.p,offsets.p};
    explicit Compare(int seed):Fast(4096,seed){}
    template<bool fresh> PHASE double bench(){
        auto start=Clock::now();
        if constexpr(fresh)encode_batched(rotated,in.p,tmp.p,out.p);
        else encode_rotated(rotated,in.p,tmp.p,out.p);
        return std::chrono::duration<double,std::milli>(Clock::now()-start).count();
    }
    void compare(int seed,bool dense){
        for(int i=0;i<N;i++){
            int g=route.p[i];
            int slot=(i/4096+3*(g/512))%8;
            if(offsets.p[i]!=64*(g/4)+8*slot+2*(g%4))throw std::logic_error("index");
        }
        if(dense){
            fill(0);
            Guard<U> x(a.p,N),y(b.p,N);
            Guard<uint16_t> z(offsets.p,N);
            Guard<Rec> src(in.p,N/2),scratch(nullptr,N/2),dst(nullptr,N);
            auto layout=rotated;
            auto& p=layout.plan;
            p.producer=x.p;p.refresh=y.p;p.index=z.p;
            encode_batched(layout,src.p,scratch.p,dst.p);
            check(R,src.p,dst.p,outer.p,route.p,d1.p,d2.p);
        }
        for(int rep=0;rep<8;rep++){
            fill(rep);
            if(rep==1)memset(in.p,0,16*(N/2));
            if(rep>=2 && rep<6){
                Rec v=in.p[0];memset(in.p,0,16*(N/2));
                in.p[rep==2?0:rep==3?N/2-1:rep==4?N/4:N/4-1]=v;
            }
            if(rep>=6){
                // Probe the two sides of each tile and rotation boundary.
                Rec v=in.p[0];memset(in.p,0,16*(N/2));
                for(int i=1024;i<N/2;i+=1024)in.p[i-(rep==6)]=v;
            }
            bench<false>();
            memcpy(ref.p,out.p,N*16);
            memset(out.p,0xaa,N*16);
            memset(tmp.p,0x66,N*8);
            bench<true>();
            if(memcmp(ref.p,out.p,N*16))throw std::logic_error("output");
        }
        printf("checked %d %d\n",seed,dense);
        unsigned tags[32];
        for(int rep=0;rep<32;++rep){
            fill(rep);bench<false>();
            tags[rep]=out.p[N-1].v[0];
        }
        for(int mode=0;mode<2;mode++)for(int order=0;order<2;order++){
            for(int t=0;t<80;t++){
                int i=(mode?t/2:t%40)-8;
                int id=(mode?t%2:t/40)^order;
                fill(i);
                auto ms=id?bench<true>():bench<false>();
                if(i>=0){
                    if(tags[i]!=out.p[N-1].v[0])throw std::logic_error("tag");
                    printf("ms %d %d %d %d %d %.6f %08x\n",seed,mode,order,i,id,ms,tags[i]);
                }
            }
        }
    }
};
}
int main(int argc,char** argv){
    setbuf(stdout,nullptr);
    for(int i=1;i<argc;++i){
        int seed=atoi(argv[i]);
        raw::Compare(seed).compare(seed,true);
    }
}
