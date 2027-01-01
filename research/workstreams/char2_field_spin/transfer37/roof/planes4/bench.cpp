#include "prelude.h"
using K=Kernel<1>;
using Quad=void(const void*,void*,const uint16_t*,const void*,size_t,const u64*,void*);
extern "C" Mix mix4;
extern "C" Prefix direct_0,direct_32;
extern "C" void routed4(const void*,void*,const uint32_t*,const uint8_t*,unsigned);
#include "scan.h"
constexpr size_t N=1<<20, M=2*N, R=N/128;
alignas(64) static u64 tw[128];
struct Work{
    P p;
    std::vector<uint32_t> inverse;
    c2::BenchPayload input,output,scratch,pi,po,tiles;
    explicit Work(int seed,int planes):
       p(N,seed),input(planes*N),output(planes*M),scratch(4*256*(R+160)),
       pi(4*N),po(4*M),tiles((32768+8192+4096)/16){
        p.stride=R+152;
        for(unsigned c=0;c<256;c++)mats[c]=c2::rs8AffineMatrix(c);
        initTable(table);
        table[19]=table[13]^_mm512_set1_epi64(c2::rs8AffineMatrix(1));
        for(int l=0;l<4;l++)for(int j=0;j<32;j++)
            tw[32*l+j]=mats[c2::hdbw::detail::normalized(l,j)];
        produce(input.p,planes*N);
    }
    void routes(){
        inverse.resize(M);
        for(size_t i=0;i<M;i++)inverse[p.route[i]*256+i/R]=64*i;
        for(auto& x:p.stripedRoute)x*=2;
        for(auto& x:p.route){require(x<R,"row index");x*=8;}
    }
};
template<bool nt> inline __attribute__((always_inline)) void put(V* p,V v){
    if constexpr(nt)_mm512_stream_si512(p,v);else _mm512_store_si512(p,v);
}
template<bool nt> inline __attribute__((always_inline)) void transpose(const V* a,size_t s,V* b,size_t t){
    V x0=_mm512_load_si512(a),x1=_mm512_load_si512(a+s);
    V x2=_mm512_load_si512(a+2*s),x3=_mm512_load_si512(a+3*s);
    V u=_mm512_shuffle_i32x4(x0,x1,0x44),v=_mm512_shuffle_i32x4(x0,x1,0xee);
    V w=_mm512_shuffle_i32x4(x2,x3,0x44),x=_mm512_shuffle_i32x4(x2,x3,0xee);
    put<nt>(b,_mm512_shuffle_i32x4(u,w,0x88));
    put<nt>(b+t,_mm512_shuffle_i32x4(u,w,0xdd));
    put<nt>(b+2*t,_mm512_shuffle_i32x4(v,x,0x88));
    put<nt>(b+3*t,_mm512_shuffle_i32x4(v,x,0xdd));
}
template<bool nt> HD35_NOINLINE void pack(const B* input,V* dst,size_t blocks){
    for(size_t i=0;i<blocks;++i){
        #pragma GCC unroll 4
        for(size_t k=0;k<128;++k)
            transpose<nt>((const V*)input+128*i+k,N/4,dst+512*i+k,128);
    }
    if constexpr(nt)_mm_sfence();
}
template<bool linear> HD35_NOINLINE void unpack(const V* src,B* output){
    #pragma GCC unroll 4
    for(size_t j=0;j<M/4;++j){
        if constexpr(linear)transpose<true>(src+64*(j/16)+j%16,16,(V*)output+j,M/4);
        else transpose<true>(src+4*j,1,(V*)output+j,M/4);
    }
    _mm_sfence();
}
template<int pad,bool packed,int ahead> HD35_NOINLINE void producer(Work& w,const B* in){
    constexpr size_t stride=R+pad;
    auto dst=(V*)w.scratch.p;
    auto tmp=(V*)w.tiles.p;
    auto prefix=tmp+512;
    for(size_t g=0;g<R;g+=4){
        if constexpr(!packed && ahead>=0){
            if constexpr(ahead){
                auto q=(const char*)(in+128*((g+4*ahead)&(R-1)));
                for(int k=0;k<128;k++)
                    for(int lane=0;lane<4;lane++)
                        _mm_prefetch(q+16*N*lane+64*k,_MM_HINT_T1);
            }
            pack<false>(in+128*g,tmp,1);
        }
        for(int lane=0;lane<4;lane++){
            const void* x=ahead<0?(const void*)(in+128*g+lane):
                (const void*)((packed?(const V*)w.pi.p+128*g:tmp)+128*lane);
            auto key=w.p.preparedBefore.data()+g*hd::beforeRegions<4>+lane;
            if constexpr(ahead<0)direct_0(x,prefix,mats);else p3_0(x,prefix,mats);
            if constexpr(!pad)routed4(prefix,dst,w.inverse.data()+256*(g+lane),key,0);
            else mix4(prefix,dst+(g+lane),64*stride,key,0,nullptr);
            if constexpr(ahead<0)direct_32(x,prefix,mats);else p3_32(x,prefix,mats);
            if constexpr(!pad)routed4(prefix,dst,w.inverse.data()+256*(g+lane)+128,key+1152,32);
            else mix4(prefix,dst+128*stride+(g+lane),64*stride,key+1152,32,nullptr);
        }
    }
    _mm_sfence();
}
struct Stages{
    Counters& cnt;
    u64 total[5][4]{};
    Sample last{};
    void start(){last=cnt.get();}
    void mark(int i){
        auto end=cnt.get();
        for(int k=0;k<4;++k)total[i][k]+=end.v[k]-last.v[k];
        last=end;
    }
};
template<bool profile,int id,int pad,Quad* scan,int ahead>
HD35_NOINLINE void sweep(Work& w,int planes,Stages& stages){
    constexpr bool full=id==2||id==32||id>=36;
    constexpr bool separate=full||id==3;
    auto& p=w.p;
    for(int i=0;i<planes;i+=id==0?1:4){
        auto in=w.input.p+i*N;
        auto out=w.output.p+i*M;
        if constexpr(profile)stages.start();
        if constexpr(id==0){
            outerAsm<K::a,K::b,K::left,K::right,K::tile,K::width,K::pitch,K::reverse,K::ahead>(p,in,w.scratch.p);
            if constexpr(profile)stages.mark(1);
            K::inner(w.scratch.p,out,p.stripedRoute.data(),p.stripedRefresh.data(),R,table);
            if constexpr(profile)stages.mark(2);
        }else{
            if constexpr(full){
                pack<true>(in,(V*)w.pi.p,R/4);
                if constexpr(profile)stages.mark(0);
            }
            producer<pad,full,ahead>(w,in);
            if constexpr(profile)stages.mark(1);
            scan(w.scratch.p,separate?w.po.p:out,p.route.data(),p.refresh.data(),
                 64*(R+pad),tw,w.tiles.p+(32768+8192)/16);
            if constexpr(profile)stages.mark(2);
            if constexpr(separate){
                unpack<(id>=36)>((V*)w.po.p,out);
                if constexpr(profile)stages.mark(3);
            }
        }
    }
}
template<int id,int pad,Quad* scan,int ahead=0>
void measure(Work& w,int planes,int reps,int pass,int event,B* ref){
    Counters cnt(sets[event]);
    if(!reps)memset(w.output.p,0xa5,planes*M*16);
    for(int j=reps?-(planes==32?2:1):0;j<(reps?reps:1);++j){
        Stages rec{cnt};
        auto a=cnt.get();auto start=Clock::now();
        if(event==2)sweep<false,id,pad,scan,ahead>(w,planes,rec);
        else sweep<true,id,pad,scan,ahead>(w,planes,rec);
        auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
        auto b=cnt.get();
        require(b.on-a.on==b.run-a.run,"multiplexed");
        if(j<0||!reps)continue;
        for(int k=0;k<4;k++)rec.total[4][k]=b.v[k]-a.v[k];
        for(int t=event==2?4:0;t<=4;t++){
            auto q=rec.total[t];
            printf("t %d %d %d %d %ld %lu %lu %lu %lu\n",pass,id,j,t,(long)ns,q[0],q[1],q[2],q[3]);
        }
    }
    if(!reps){
        for(size_t k=0;k<planes*M;k++)if(!(ref[k]==w.output.p[k])){
            printf("mismatch id %d plane %zu index %zu expected %lx got %lx\n",id,k/M,k%M,ref[k].lo,w.output.p[k].lo);
            std::abort();
        }
    }
    printf("hash %d %d %lu\n",pass,id,hash(w.output.p,planes*M));
}
int main(int argc,char** argv){
    require(argc==7,"arguments");setvbuf(stdout,nullptr,_IOLBF,0);
    int seed=atoi(argv[1]),planes=atoi(argv[2]),reps=atoi(argv[3]),passes=atoi(argv[4]),event=atoi(argv[5]);
    require((planes==4||planes==32)&&passes>0&&passes<=12&&reps>=0&&reps<50&&event>=0&&event<10,"settings");
    Work w(seed,planes);
    static_assert(sizeof(w.p.refresh[0])==32);
    c2::BenchPayload ref(!reps?planes*M:4);
    if(!reps){
        for(int i=0;i<planes;i++){
            reference<4>(w.p,w.input.p+i*N,ref.p+i*M);
            printf("dense %d %lu\n",i,hash(ref.p+i*M,M));
        }
    }
    w.routes();
    for(int j=0;j<passes;++j){
        std::string seq=argv[6];
        if(j&1)std::reverse(seq.begin(),seq.end());
        std::rotate(seq.begin(),seq.begin()+(j/2)%seq.size(),seq.end());
        for(char v:seq)switch(v){
#define GO(i,pad,q,h) case (i<10?'0'+i:i<36?'a'+i-10:'A'+i-36):measure<i,pad,quad##q,h>(w,planes,reps,j,event,ref.p);break
            GO(0,38,0,0);GO(1,38,0,0);GO(2,38,1,0);GO(3,38,1,0);
            GO(4,38,2,0);GO(5,38,3,0);GO(6,38,4,0);GO(7,38,5,0);
            GO(8,38,0,1);GO(9,38,0,2);
#include "extra.inc"
            default:std::abort();
        }
    }
}
