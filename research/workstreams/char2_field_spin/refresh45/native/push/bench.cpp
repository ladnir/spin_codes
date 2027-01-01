#include "reference.inc"
#include "packed45.h"
namespace raw {
struct Fast:Plan {
    Buf<uint8_t> a9{N*9+64},b9{N*9+64};
    Buf<uint16_t> indices{N};
    Packed45 fast;
    Fast(int groups,int seed):Plan(groups,seed),fast(R,t,outer.p,d1.p,d2.p,route.p,a9.p,b9.p,indices.p){}
    static constexpr int count=4;
    template<bool split> double dispatch(int i){
        switch(i){
            case 0:return execute<split>(3);
            case 1:return fast.encode<carry2,split>(t,in.p,tmp.p,out.p);
            case 2:return fast.encode<carry3,split>(t,in.p,tmp.p,out.p);
            case 3:return fast.encode<carry0,split>(t,in.p,tmp.p,out.p);
        }
        std::abort();
    }
    double go(int i,bool split){return split?dispatch<true>(i):dispatch<false>(i);}
    void trial(int seed,int reps,bool dense){
        fill(0);
        execute<false>(3);
        if(dense)oracle(R,in.p,out.p,outer.p,route.p,d1.p,d2.p);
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
        raw::Fast(4096,seed).trial(seed,reps,argc>2);
        if(argc<3)break;
    }
}
