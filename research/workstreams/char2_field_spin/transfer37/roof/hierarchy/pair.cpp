#include "prelude.h"
#include "pair.h"
using K=Kernel<17>;
constexpr size_t n=1<<20;
struct Buffers{
    P p{n,271};
    c2::BenchPayload in{n+1024},scratch{2*n+256*152},out{2*n},aux{5*n/16},ref{2*n};
    Buffers(){
        p.stride=p.rows+152;
        produce(in.p,n);produce(aux.p,aux.count);
        reference<4>(p,in.p,ref.p);
        for(auto& x:p.stripedRoute)x*=2;
    }
};
template<auto a,auto b> void test(Buffers& x,const char* name,int pass,int g){
    auto& p=x.p;
    auto* s=x.scratch.p;auto* in=x.in.p;auto* out=x.out.p;

    Counters cnt(groups[g]);
    for(int r=-4;r<17;++r){
        produce(in,n);
        auto i=cnt.get();auto t=Clock::now();
        if constexpr(a==nullptr){
            outerAsm<K::a,K::b,K::left,K::right,K::tile,K::width,K::pitch,K::reverse,K::ahead>(p,in,s);
            K::inner(s,out,p.stripedRoute.data(),p.stripedRefresh.data(),p.rows,table);
        }else{
            a(in,p.preparedBefore.data(),s);
            _mm_sfence();
            b(s,x.aux.p,out);
            _mm_sfence();
        }
        auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-t).count();
        auto j=cnt.get();
        require(j.on-i.on==j.run-i.run,"multiplexed");
        if(r>=0)printf("%s %d %zu %d %d %ld %lu %lu %lu %lu\n",name,pass,n,g,r,long(ns),
            j.v[0]-i.v[0],j.v[1]-i.v[1],j.v[2]-i.v[2],j.v[3]-i.v[3]);
    }
    if constexpr(a==nullptr)require(std::equal(out,out+2*n,x.ref.p),"encode");
    else for(size_t i=0;i<2*n;i+=16)
        require(std::equal(out+i,out+i+16,in+(i/32)*16),"copy");
    printf("# checked %s %d %d %lu\n",name,pass,g,hash(out,2*n));
}
int main(){
    for(unsigned c=0;c<256;c++)mats[c]=c2::rs8AffineMatrix(c);
    initTable(table);
    table[19]=table[13]^_mm512_set1_epi64(c2::rs8AffineMatrix(1));
    Buffers x;
    require(x.p.preparedBefore.size()*sizeof(x.p.preparedBefore[0])==9*n/2,"key size");
    for(int pass=0;pass<6;++pass){
        std::array<int,4> order={0,1,2,3};
        if(pass&1)std::reverse(order.begin(),order.end());
        std::rotate(order.begin(),order.begin()+pass/2,order.end());
        for(int g:{5,0,1,2})for(int id:order)switch(id){
            case 0:test<nullptr,nullptr>(x,"full",pass,g);break;
            case 1:test<Abase,Bbase>(x,"base",pass,g);break;
            case 2:test<Anear,Bnear>(x,"near",pass,g);break;
            case 3:test<Afar,Bfar>(x,"far",pass,g);break;
        }
    }
}
