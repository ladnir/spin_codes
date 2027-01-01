// Included after gf37.cpp in the pinned GF256 experiment.
namespace tower {
using U=unsigned __int128;
using M=__m128i;
using Clock=std::chrono::steady_clock;
static thread_local uint64_t setup_ns;
inline V load(const void *p){return _mm512_loadu_si512(p);}
inline void put(void *p,V x){_mm512_storeu_si512(p,x);}
inline V x3(V a,V b,V c){return _mm512_ternarylogic_epi64(a,b,c,0x96);}

// Convert the images c, X*c, ..., X^15*c into 16 columns simultaneously.
// B128 uses X^128 = X^7 + X^2 + X + 1. Store a cyclic diagonal per key.
// After rotating the input by h and the partial sum by g, output i needs
// byte i+g+h. Before rotation it is at byte j=i+g.
struct alignas(64) Key {M diag[16];};
static void prepare(Key *keys,const u64 *to,const void *weights,size_t rows){
    for(size_t r=0;r<rows;r+=4){
        alignas(64) U col[64];
        for(int a=0;a<4;a++){
            U c;__builtin_memcpy(&c,(const char*)weights+16*(r+a),16);
            for(int i=0;i<16;i++){
                col[16*a+i]=c;
                c=(c<<1)^((0-(c>>127))&0x87);
            }
        }
        gf37_basis(to,col,col,64);
        for(int a=0;a<4;a++){
            auto m=(const unsigned char*)(col+16*a);
            auto out=(unsigned char*)&keys[r+a];
            for(int d=0;d<16;d++){
                int h=d&3,g=d-h;
                for(int j=0;j<16;j++)out[d*16+j]=m[16*((j+h)&15)+((j-g)&15)];
            }
        }
    }
}

template<int I> inline __attribute__((always_inline)) V rot(V x){
    if constexpr(I==0)return x;
    else return _mm512_alignr_epi8(x,x,I);
}
inline __attribute__((always_inline)) V prod(V a,V b){return _mm512_gf2p8mul_epi8(a,b);}
template<int I> inline __attribute__((always_inline)) V group(V z,V a,V b,V c,V d,const V *m){
    V lo=x3(z,prod(a,m[I]),prod(b,m[I+1]));
    return x3(lo,prod(c,m[I+2]),prod(d,m[I+3]));
}
template<int unroll>
__attribute__((noinline)) static void addrow(const V* src,V *out,const Key& key,int count){
    V m[16];
    #pragma GCC unroll 16
    for(int j=0;j<16;j++)m[j]=_mm512_broadcast_i32x4(key.diag[j]);
    for(int i=0;i<count;i+=unroll){
        #pragma GCC unroll 4
        for(int j=0;j<unroll;j++){
            V a=load(src+i+j),b=rot<1>(a),c=rot<2>(a),d=rot<3>(a);
            V f=group<0>(load(out+i+j),a,b,c,d,m);
            V g=group<4>(_mm512_setzero_si512(),a,b,c,d,m);
            V h=group<8>(_mm512_setzero_si512(),a,b,c,d,m);
            V l=group<12>(_mm512_setzero_si512(),a,b,c,d,m);
            put(out+i+j,x3(f,rot<4>(g),rot<8>(h))^rot<12>(l));
        }
    }
}
template<int U>
static void dense(const V *src,V *out,const Key *keys,size_t rows,size_t n,size_t width){
    for(size_t i=0;i<n;i+=width){
        __builtin_memset(out+i,0,64*width);
        for(size_t r=0;r<rows;r++)
            addrow<U>(src+r*n+i,out+i,keys[r],width);
    }
}


using Roll=void(const V*,V*,const Key&,int);
extern "C" Roll roll0,roll1,roll2,roll3;
template<Roll *fn>
void deferred(const V *src,V *out,const Key *keys,size_t rows,size_t n){
    // Four outstanding rotated sums per vector, 16 KiB in total.
    alignas(64) V acc[4][64];
    for(size_t i=0;i<n;i+=64){
        __builtin_memset(acc,0,sizeof(acc));
        for(size_t r=0;r<rows;r++)fn(src+r*n+i,acc[0],keys[r],64);
        for(int j=0;j<64;j++)
            put(out+i+j,x3(acc[0][j],rot<4>(acc[1][j]),rot<8>(acc[2][j]))^rot<12>(acc[3][j]));
    }
}
template<Roll *fn,int N>
void rolling(const V *src,V *out,const Key *keys,size_t rows,size_t n){
    for(size_t i=0;i<n;i+=N){
        __builtin_memset(out+i,0,64*N);
        for(size_t r=0;r<rows;r++)fn(src+r*n+i,out+i,keys[r],N);
    }
}

// Polynomial-basis control. Carry the low, cross and high polynomial
// products for a column tile through all rows. Reduce just once at the end.
inline V reduce(V lo,V mid,V hi){
    lo^=_mm512_bslli_epi128(mid,8);
    hi^=_mm512_bsrli_epi128(mid,8);
    const V p=_mm512_set1_epi64(0x87);
    V top=_mm512_clmulepi64_epi128(hi,p,0x01);
    V bot=_mm512_clmulepi64_epi128(hi,p,0x00);
    V rem=_mm512_clmulepi64_epi128(top,p,0x01);
    return x3(lo,bot,x3(rem,_mm512_bslli_epi128(top,8),_mm512_setzero_si512()));
}
struct Wide { V lo,mid,hi; };
inline __attribute__((always_inline)) void add(Wide& d,V a,V b){
    d.lo^=_mm512_clmulepi64_epi128(a,b,0);
    d.mid=x3(d.mid,_mm512_clmulepi64_epi128(a,b,1),_mm512_clmulepi64_epi128(a,b,16));
    d.hi^=_mm512_clmulepi64_epi128(a,b,17);
}
template<int T,bool convert>
static __attribute__((noinline)) void pair(const V* src,const M* alpha,const M* beta,V* a,V* b,
                                           size_t rows,size_t n,const u64* from){
    alignas(64) V tile[T];
    alignas(64) Wide x[T],y[T];
    for(size_t i=0;i<n;i+=T){
        __builtin_memset(x,0,sizeof(x));
        __builtin_memset(y,0,sizeof(y));
        for(size_t r=0;r<rows;r++){
            const V *p=src+r*n+i;
            if constexpr(convert){gf37_basis(from,p,tile,4*T);p=tile;}
            V c=_mm512_broadcast_i32x4(_mm_loadu_si128(alpha+r));
            V d=_mm512_broadcast_i32x4(_mm_loadu_si128(beta+r));
            #pragma GCC unroll 4
            for(int j=0;j<T;j++){
                V z=load(p+j);
                add(x[j],z,c);
                add(y[j],z,d);
            }
        }
        for(int j=0;j<T;j++){
            put(a+i+j,reduce(x[j].lo,x[j].mid,x[j].hi));
            put(b+i+j,reduce(y[j].lo,y[j].mid,y[j].hi));
        }
    }
}
} // namespace tower

extern "C" uint64_t setup_time() noexcept {return std::exchange(tower::setup_ns,0);}
extern "C" int direct_row(const P *p,Work *w,const void *x,void *y) noexcept {
    if(p->k!=w->k || ((uintptr_t(x)|uintptr_t(y))&63))return 1;
    run(*p,static_cast<const B*>(x),w->tmp.p,static_cast<B*>(y));
    return 0;
}
extern "C" int combine(int mode,const u64* to,const u64* from,const V* src,
                        const __m128i* alpha,const __m128i* beta,V* a,V* b,size_t rows,size_t k,
                        void *workspace) noexcept {
    using namespace tower;
    if((rows!=512 && rows!=128 && rows!=32) || k*rows!=(1u<<25))return 1;
    const size_t n=k/4;
    if(mode==1){pair<32,false>(src,alpha,beta,a,b,rows,n,from);return 0;}
    if(mode==2){pair<32,true>(src,alpha,beta,a,b,rows,n,from);return 0;}
    if(mode<3 || mode>14)return 1;
    auto keys=static_cast<Key*>(workspace);
    for(int side=0;side<2;side++){
        V *dst=side?b:a;
        auto t=tower::Clock::now();
        prepare(keys,to,side?beta:alpha,rows);
        setup_ns+=std::chrono::duration_cast<std::chrono::nanoseconds>(tower::Clock::now()-t).count();
        size_t width=64u<<((mode-3)%3);
        if(mode==9)rolling<roll0,256>(src,dst,keys,rows,n);
        else if(mode==10)rolling<roll1,256>(src,dst,keys,rows,n);
        else if(mode==11)deferred<roll2>(src,dst,keys,rows,n);
        else if(mode==12)deferred<roll3>(src,dst,keys,rows,n);
        else if(mode==13)rolling<roll0,512>(src,dst,keys,rows,n);
        else if(mode==14)rolling<roll1,512>(src,dst,keys,rows,n);
        else if(mode<=5)dense<1>(src,dst,keys,rows,n,width);
        else dense<2>(src,dst,keys,rows,n,width);
        gf37_basis(from,dst,dst,k);
    }
    return 0;
}
