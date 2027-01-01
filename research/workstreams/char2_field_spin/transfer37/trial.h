#include <string>
#include <array>
#include <algorithm>
using P=Plan<4>;
using B=Block;
namespace hd=c2::hdgroup;
#include "schedule.h"
template<int V> __attribute__((noinline))
static void encode(const P& p,const B* in,B* out,B* tmp){
    if constexpr(V==0){outer(p,in,tmp);inner<true>(p,tmp,out);}
    if constexpr(V==1){hd::forward<4,false,64>(p.k,p.stride,in,tmp,p.preparedBefore.data(),nullptr);inner<true>(p,tmp,out);}
    if constexpr(V==2){forwardPipelined<true>(p,in,out,tmp);}
    if constexpr(V==3){hd::forward<4,false,64>(p.k,p.stride,in,tmp,p.preparedBefore.data(),nullptr);inner<false>(p,tmp,out);}
    if constexpr(V>=4) tuned<V>(p,in,out,tmp);
}

template<int V>
void trial(P& p,B* in,B* out,B* tmp,B* ref,size_t planes,int reps,int pass){
    if(!reps){
        std::memset(tmp,0x57,p.scratch()*16);
        std::memset(out,0xd3,p.n*16);
        encode<V>(p,in,out,tmp);
        require(std::equal(out,out+p.n,ref),"dense mismatch");
        std::cout<<"check,"<<p.k<<","<<V<<","<<hash(out,p.n)<<std::endl;
        return;
    }
    std::vector<double> times(reps);
    uint64_t witness=0;
    for(int i=-3;i<reps;++i){
        if(planes==1)produce(in,p.k);
        auto start=Clock::now();
        for(size_t r=0;r<planes;++r)
            encode<V>(p,in+r*p.k,out+r*p.n,tmp);
        auto stop=Clock::now();
        if(i>=0)times[i]=std::chrono::duration<double,std::milli>(stop-start).count();
        witness^=out[(uint64_t(i+3)*104729)%(p.n*planes)].lo;
    }
    std::sort(times.begin(),times.end());
    std::cout<<"run,"<<p.k<<","<<planes<<","<<pass<<","<<V<<","<<reps<<","<<std::setprecision(8)<<times[reps/2]
        <<","<<times[reps/10]<<","<<times[9*reps/10]<<","<<hash(out,p.n*planes)<<","<<witness<<std::endl;
}
int main(int argc,char** argv){
    if(argc!=8) return 2;
    unsigned lg=std::stoul(argv[1]);
    auto seed=std::stoull(argv[2]);
    int fresh=std::stoi(argv[3]),reps=std::stoi(argv[4]),passes=std::stoi(argv[5]);
    std::string order(argv[6]);
    int first=std::stoi(argv[7]);
    require((lg==13||lg==16||lg==17||lg==18||lg==20)&&reps>=0&&reps<=501&&passes>=1&&passes<=9&&!order.empty(),"args");
    P p(1ull<<lg,seed);
    size_t planes=fresh?(1ull<<25)/p.k:1;
    c2::BenchPayload in(p.k*planes),out(p.n*planes),scratch(p.scratch()),ref(p.n);
    produce(in.p,p.k*planes);
    if(!reps)reference<4>(p,in.p,ref.p);
    std::cout<<"suite,"<<lg<<","<<seed<<","<<order<<","<<planes<<std::endl;
    for(int j=0;j<passes;++j){
        auto seq=order;
        if((first+j)&1)std::reverse(seq.begin(),seq.end());
        if(first+j>=2)std::rotate(seq.begin(),seq.begin()+((first+j)/2)%seq.size(),seq.end());
        for(char v:seq)switch(v){
#define BENCH(ID,C) case C: trial<ID>(p,in.p,out.p,scratch.p,ref.p,planes,reps,first+j);break
            BENCH(0,'0'); BENCH(1,'1'); BENCH(2,'2'); BENCH(3,'3');
            BENCH(4,'4'); BENCH(5,'5'); BENCH(6,'6'); BENCH(7,'7');
            BENCH(8,'8'); BENCH(9,'9'); BENCH(10,'a'); BENCH(11,'b');
            BENCH(12,'c'); BENCH(13,'d'); BENCH(14,'e'); BENCH(15,'f');
            BENCH(16,'g'); BENCH(17,'h'); BENCH(18,'i'); BENCH(19,'j'); BENCH(20,'k');
            BENCH(21,'l'); BENCH(22,'m');
            default: return 3;
        }
    }
}
