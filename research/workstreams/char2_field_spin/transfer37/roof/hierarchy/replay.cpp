// Same template, plan and assembly as tune 17. Reduced working sets are diagnostics.
#include "prelude.h"
constexpr size_t full=1<<20;
using K=Kernel<17>;
template<int regions> void scanTest(const P& p,const B* scratch,B* out,const B* ref,int g){
    constexpr auto call=ScanPrefix<regions>::fn;
    const size_t count=regions*p.rows;
    auto run=[&](B* dst){call(scratch,dst,p.stripedRoute.data(),p.stripedRefresh.data(),p.rows,table);};
    if(!g){
        run(out);
        require(std::equal(out,out+count,ref),"scan mismatch");
        printf("# checked scan %zu %d %lu\n",p.k,regions,hash(out,count));
    }
    // All output lines are distinct within the sample. The same source prefix
    // is replayed, with precisely the original state and boundary conditions.
    measure(p.k==full?"scan":"short",count*16+count*2+count/2,full,g,11,[&]{
        for(size_t j=0;j<2*full;j+=count)run(out+j);
    });
}
template<size_t blocks> HD35_NOINLINE static void emitRing(const P& p,const B* input,B* scratch){
    for(size_t g=0;g<p.rows;g+=4){
        const size_t idx=g&(blocks*4-1);
        const auto* key=p.preparedBefore.data()+idx*hd::beforeRegions<4>;
        group<K::a,K::left,0,1,128>(input+128*idx,scratch+g,p.stride,key,input+128*((idx+8)&(blocks*4-1)));
        group<K::b,K::right,1,1,128>(input+128*idx,scratch+128*p.stride+g,p.stride,key,nullptr);
    }
    for(int r=0;r<256;++r)_mm512_store_si512(scratch+r*p.stride+p.rows,_mm512_setzero_si512());
    _mm_sfence();
}
template<size_t blocks> void emitTest(const P& p,const B* input,B* scratch,const B* expected,int g){
    auto run=[&]{emitRing<blocks>(p,input,scratch);};
    if(!g){
        run();
        for(size_t r=0;r<256;++r)
            for(size_t j=0;j<p.rows;j+=blocks*4)
                require(std::equal(scratch+r*p.stride+j,scratch+r*p.stride+j+blocks*4,expected+r*p.stride),"producer mismatch");
        printf("# checked producer %zu\n",blocks);
    }
    measure("outer",blocks*(8192+2304)+8192,full,g,11,run);
}
void ladder(size_t n){
    P p(n,271);
    p.stride=p.rows+152;
    c2::BenchPayload in(n),scratch(p.scratch()),other(p.scratch()),out(2*full),ref(p.n);
    produce(in.p,p.k);
    reference<4>(p,in.p,ref.p);
    for(auto& x:p.stripedRoute)x*=2;
    auto emit=[&]{outerAsm<K::a,K::b,K::left,K::right,K::tile,K::width,K::pitch,K::reverse,K::ahead>(p,in.p,scratch.p);};
    auto consume=[&]{K::inner(scratch.p,out.p,p.stripedRoute.data(),p.stripedRefresh.data(),p.rows,table);};
    emit();consume();
    require(std::equal(out.p,out.p+p.n,ref.p),"full mismatch");
    for(int g:{0,1,2,3,4,5}){
        if(n==full){
            for(int i=-2;i<13;++i){
                produce(in.p,p.k);
                Counters cnt(groups[g]);
                auto a=cnt.get();auto t=Clock::now();emit();
                auto b=cnt.get();auto t2=Clock::now();consume();
                auto t3=Clock::now();auto c=cnt.get();
                require(c.on-a.on==c.run-a.run,"multiplexed");
                if(i<0)continue;
                auto log=[&](const char* label,const Sample& x,const Sample& y,auto dt){
                    long ns=std::chrono::duration_cast<std::chrono::nanoseconds>(dt).count();
                    printf("%s %zu %zu %d %d %ld %lu %lu %lu %lu\n",label,n*16,n,g,i,ns,
                        y.v[0]-x.v[0],y.v[1]-x.v[1],y.v[2]-x.v[2],y.v[3]-x.v[3]);
                };
                log("actualO",a,b,t2-t);log("actualI",b,c,t3-t2);log("actual",a,c,t3-t);
            }
            require(std::equal(out.p,out.p+p.n,ref.p),"actual mismatch");
#define O(b) emitTest<b>(p,in.p,other.p,scratch.p,g)
            O(1);O(32);O(256);O(1024);O(2048);
#undef O
        }
#define I(b) scanTest<b>(p,scratch.p,out.p,ref.p,g)
        I(1);I(4);I(16);I(64);I(128);I(256);
#undef I
    }
}
int main(){
    for(unsigned c=0;c<256;c++)mats[c]=c2::rs8AffineMatrix(c);
    initTable(table);
    table[19]=table[13]^_mm512_set1_epi64(c2::rs8AffineMatrix(1));
    ladder(full);ladder(1<<17);
}
