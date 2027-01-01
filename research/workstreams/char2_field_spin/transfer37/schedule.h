#pragma once
// Compile one width per binary. Both keep the original four-record layout.
namespace fast37 {
#define INLINE37 inline __attribute__((always_inline))
using hd::normalized;
using u8=std::uint8_t;
using u16=std::uint16_t;
template<int n,class F> INLINE37 void lanes(F f){
    [&]<size_t... I>(std::index_sequence<I...>){(f(std::integral_constant<int,I>{}),...);}(std::make_index_sequence<n>{});
}
#if defined(__AVX512F__) || defined(CHECK_WIDE)
using V=__m512i;
INLINE37 V key(V a,const u8* p){return hd::diagonalProduct(a,p);}
template<int c> INLINE37 V mul(V a){return c2::rs8ConstantMultiply<true,c>(a);}
INLINE37 V routed(const B* base,const u16* idx){
    auto pair=[&](int j){
        auto a=_mm_load_si128((const __m128i*)(base+idx[j]));
        auto b=_mm_load_si128((const __m128i*)(base+idx[j+1]));
        return _mm256_inserti128_si256(_mm256_castsi128_si256(a),b,1);
    };
    return _mm512_inserti64x4(_mm512_castsi256_si512(pair(0)),pair(2),1);
}
template<bool NT> INLINE37 void put(B* dest,V x){
    if constexpr(NT)_mm512_stream_si512((V*)dest,x);else _mm512_store_si512(dest,x);
}
#else
using V=__m256i;
INLINE37 V key(V a,const u8* p){
    uint16_t k;__builtin_memcpy(&k,p,2);
    auto coeff=_mm256_shuffle_epi8(_mm256_set1_epi16(k),_mm256_setr_epi64x(0,0,0x0101010101010101LL,0x0101010101010101LL));
    return _mm256_gf2p8mul_epi8(a,coeff);
}
template<int c,int d=c> INLINE37 V mul(V a){
    constexpr auto m=c2::rs8AffineMatrix(c),n=c2::rs8AffineMatrix(d);
    return _mm256_gf2p8affine_epi64_epi8(a,_mm256_setr_epi64x(m,m,n,n),0);
}
INLINE37 V routed(const B* base,const u16* idx){
    auto a=_mm_load_si128((const __m128i*)(base+idx[0]));
    auto b=_mm_load_si128((const __m128i*)(base+idx[1]));
    return _mm256_inserti128_si256(_mm256_castsi128_si256(a),b,1);
}
template<bool NT> INLINE37 void put(B* dest,V x){
    if constexpr(NT)_mm256_stream_si256((V*)dest,x);else _mm256_store_si256((V*)dest,x);
}
#endif
constexpr unsigned W=sizeof(V)/16, parts=4/W;
template<int c> INLINE37 void fwd(V& a,V& b){
    if constexpr(c!=0)a^=mul<c>(b);
    b^=a;
}
template<int c> INLINE37 void adj(V& a,V& b){
    a^=b;
    if constexpr(c!=0)b^=mul<c>(a);
}
struct Quad { V a,b,c,d; };
struct Carry {Quad s[parts];};
template<int off,bool NT,bool Direct> INLINE37 void emit(Quad q,Quad& acc,const B* base,const u16* ix,B* y){
    constexpr auto t=normalized(1,off);
    auto [a,b,c,d]=q;
    fwd<t>(a,c); fwd<t>(b,d); fwd<off>(a,b); fwd<off+2>(c,d);
    V x0=routed(base,ix),x1=routed(base,ix+4),x2=routed(base,ix+8),x3=routed(base,ix+12);
    a^=x0;b^=x1;c^=x2;d^=x3;
    put<NT>(y,a);put<NT>(y+4,b);put<NT>(y+8,c);put<NT>(y+12,d);
    if constexpr(Direct){a=x0;b=x1;c=x2;d=x3;}
    adj<off>(a,b); adj<off+2>(c,d); adj<t>(a,c); adj<t>(b,d);
    if constexpr(off==0)acc={a,b,c,d};
    else {acc.a^=a;acc.b^=b;acc.c^=c;acc.d^=d;}
}
#if !defined(__AVX512F__) && !defined(CHECK_WIDE)
template<int base,bool inv> INLINE37 void local(Quad& v){
    constexpr int k=normalized(1,base), l=normalized(1,base+4);
    if constexpr(inv){
        v.b^=v.a; v.d^=v.c;
        v.a^=mul<base,base+4>(v.b);v.c^=mul<base+2,base+6>(v.d);
        v.c^=v.a; v.d^=v.b;
        v.a^=mul<k,l>(v.c);v.b^=mul<k,l>(v.d);
    }else{
        v.a^=mul<k,l>(v.c);v.b^=mul<k,l>(v.d);
        v.c^=v.a;v.d^=v.b;
        v.a^=mul<base,base+4>(v.b);v.c^=mul<base+2,base+6>(v.d);
        v.b^=v.a;v.d^=v.c;
    }
}
template<int start> INLINE37 V inv8(V x){
    constexpr int k=normalized(2,start);
    auto delta=x^_mm256_permute2x128_si256(x,x,1);
    if constexpr(k==0)return _mm256_blend_epi32(x,delta,0xf0);
    return _mm256_blend_epi32(x^mul<k>(delta),delta,0xf0);
}
template<int start> INLINE37 V out8(V x){
    constexpr int k=normalized(2,start);
    return _mm256_permute2x128_si256(x,x,0)^mul<k,k^1>(_mm256_permute2x128_si256(x,x,0x11));
}
INLINE37 void join(V& a,V& b){
    auto x=inv8<0>(a),y=inv8<8>(b);
    auto p=mul<normalized(3,16)>(x^y);
    a=out8<16>(x^p);b=out8<24>(y^p);
}
#endif
INLINE37 void refresh(Carry& r,Carry& z,const sr::ByteDiagonalRefresh& t){
#if defined(__AVX512F__) || defined(CHECK_WIDE)
    sr::State a,b;
    __builtin_memcpy(&a,&r,sizeof a);__builtin_memcpy(&b,&z,sizeof b);
    hd::finishStriped(a,b,t);__builtin_memcpy(&r,&a,sizeof r);
#else
    lanes<2>([&](auto j){
        auto& v=z.s[j];auto& u=r.s[j];
        const u8* d=t.before.data()+2*j;
        v={key(v.a^u.a,d),key(v.b^u.b,d+4),key(v.c^u.c,d+8),key(v.d^u.d,d+12)};
        local<j*8,true>(v);
    });
    auto& x=z.s[0];auto& y=z.s[1];
    join(x.a,y.a);join(x.b,y.b);join(x.c,y.c);join(x.d,y.d);
    lanes<2>([&](auto j){
        auto& v=z.s[j];local<16+j*8,false>(v);
        const u8* d=t.after.data()+2*j;
        r.s[j]={key(v.a,d),key(v.b,d+4),key(v.c,d+8),key(v.d,d+12)};
    });
#endif
}
template<int ahead,bool NT,bool Direct,bool interleave=false>
__attribute__((noinline)) void scan(const P& p,const B* tmp,B* out,Carry& r,unsigned first,unsigned last){
    for(unsigned reg=first;reg<last;++reg){
        const B* base=tmp+(reg-first)*p.stride;
        for(size_t i=0;i<p.rows;i+=64){
            size_t k=reg*p.rows+i;
            const u16* ix=p.stripedRoute.data()+k;
            if constexpr(ahead>0)if(reg+ahead<last){
                const auto* pre=(const char*)(base+ahead*p.stride+i);
                lanes<16>([&](auto j){_mm_prefetch(pre+64*j,_MM_HINT_T1);});
            }
            Carry z;
            if constexpr(interleave){
                lanes<4>([&](auto l){
                    lanes<parts>([&](auto j){
                        constexpr int offset=16*l+j*W;
                        emit<4*l,NT,Direct>(r.s[j],z.s[j],base,ix+offset,out+k+offset);
                    });
                });
            }else lanes<parts>([&](auto j){
                lanes<4>([&](auto l){
                    constexpr int offset=16*l+j*W;
                    emit<4*l,NT,Direct>(r.s[j],z.s[j],base,ix+offset,out+k+offset);
                });
            });
            refresh(r,z,p.stripedRefresh[k/64]);
        }
    }
}

struct alignas(64) Line{ V v[parts]; };
template<int off> INLINE37 void leaf(V* v){
    lanes<4>([&](auto j){fwd<normalized(2,off)>(v[j],v[j+4]);});
    fwd<normalized(1,off)>(v[0],v[2]); fwd<normalized(1,off)>(v[1],v[3]);
    fwd<normalized(1,off+4)>(v[4],v[6]); fwd<normalized(1,off+4)>(v[5],v[7]);
    lanes<4>([&](auto j){fwd<off+2*j>(v[2*j],v[2*j+1]);});
}
template<int off> __attribute__((noinline)) void eval32(const B* in,Line* __restrict out){
    const auto load=[&](int j,int i){
        V x;__builtin_memcpy(&x,in+4*i+W*j,sizeof(V));return x;};
    lanes<parts>([&](auto j){
        alignas(64) V t[32];
        lanes<8>([&](auto i){
            auto a=load(j,i),b=load(j,i+8),c=load(j,i+16),d=load(j,i+24);
            fwd<normalized(4,off)>(a,c); fwd<normalized(4,off)>(b,d);
            fwd<normalized(3,off)>(a,b); fwd<normalized(3,off+16)>(c,d);
            t[i]=a;t[i+8]=b;t[i+16]=c;t[i+24]=d;
        });
        lanes<4>([&](auto l){
            auto v=t+8*l;leaf<off+8*l>(v);
            lanes<8>([&](auto i){out[8*l+i].v[j]=v[i];});
        });
    });
}
INLINE37 void t2(V a,V b,const u8* key0,V& x,V& y){
    auto p=key(a^b,key0);x=p^key(b,key0+4);y=p^key(a,key0+8);
}
template<bool stream> INLINE37 void store_column(const Line* x,const u8* keys,B* dest,size_t stride){
    lanes<parts>([&](auto j){
        const u8* p=keys+j*W;
        auto a=x[0].v[j],b=x[32].v[j],c=x[64].v[j],d=x[96].v[j];
        V u,v,g,h,m,n;
        t2(a^c,b^d,p,u,v); t2(a,b,p+12,g,h); t2(c,d,p+24,m,n);
        auto out=dest+W*j;
        put<stream>(out,u^m);put<stream>(out+stride,v^n);
        put<stream>(out+2*stride,u^g);put<stream>(out+3*stride,v^h);
    });
}
template<int off,int cache,int pf>
__attribute__((noinline)) void half(const P& p,const B* input,B* tmp,size_t start,size_t end){
    Line x[128];
    const auto stride=p.stride;
    for(size_t g=start;g<end;g+=4){
        const B* src=input+g*128;
        const u8* keys=p.preparedBefore.data()+g*hd::beforeRegions<4>+off*36;
        if constexpr(pf>0)if(g+4*pf<end){
            auto next=(const char*)(src+4*pf*128);
            auto coeff=(const char*)(keys+4*pf*hd::beforeRegions<4>);
            for(int i=0;i<128;i+=4)_mm_prefetch(next+64*i,_MM_HINT_T1);
            for(int i=0;i<18;++i)_mm_prefetch(coeff+64*i,_MM_HINT_T1);
        }
        eval32<off>(src,x);eval32<off>(src+128,x+32);
        eval32<off>(src+256,x+64);eval32<off>(src+384,x+96);
        for(unsigned j=0;j<32;j+=4){
            lanes<4>([&](auto c){
                store_column<(c>=cache)>(x+j+c,keys+36*(j+c),tmp+g+(j+c)*4*stride,stride);
            });
        }
    }
}
template<int cache,int prefetch,int ahead,bool halves,bool outNT,bool direct,bool interleave=false>
void run(const P& p,const B* in,B* out,B* temp){
    Carry q{};
    if constexpr(halves){
        half<0,cache,prefetch>(p,in,temp,0,p.rows);
        if constexpr(cache!=4)_mm_sfence();
        scan<ahead,outNT,direct,interleave>(p,temp,out,q,0,128);
        half<32,cache,prefetch>(p,in,temp,0,p.rows);
        if constexpr(cache!=4)_mm_sfence();
        scan<ahead,outNT,direct,interleave>(p,temp,out,q,128,256);
    }else{
        for(size_t g=0;g<p.rows;g+=64){
            half<0,cache,prefetch>(p,in,temp,g,g+64);
            half<32,cache,prefetch>(p,in,temp+128*p.stride,g,g+64);
        }
        if constexpr(cache!=4)_mm_sfence();
        scan<ahead,outNT,direct,interleave>(p,temp,out,q,0,256);
    }
    if constexpr(outNT)_mm_sfence();
}
#undef INLINE37
}
template<int id> static void tuned(const P& p,const B* in,B* out,B* tmp){
    using namespace fast37;
    if constexpr(id==4){ Carry q{};outer(p,in,tmp);scan<1,true,false>(p,tmp,out,q,0,256);_mm_sfence(); }
    if constexpr(id==5)run<0,0,1,false,true,false>(p,in,out,tmp);
    if constexpr(id==6)run<4,0,1,false,true,false>(p,in,out,tmp);
    if constexpr(id==7)run<4,0,1,true,true,false>(p,in,out,tmp);
    if constexpr(id==8)run<1,2,1,false,true,false>(p,in,out,tmp);
    if constexpr(id==9)run<0,2,2,false,true,true>(p,in,out,tmp);
    if constexpr(id==10)run<4,0,0,true,false,false>(p,in,out,tmp);
    if constexpr(id==11)run<0,0,0,false,true,true>(p,in,out,tmp);
    if constexpr(id==12)run<4,0,1,true,false,false>(p,in,out,tmp);
    if constexpr(id==13)run<4,0,0,true,true,false>(p,in,out,tmp);
    if constexpr(id==14)run<0,0,1,false,false,false>(p,in,out,tmp);
    if constexpr(id==15)run<0,0,1,false,true,true>(p,in,out,tmp);
    if constexpr(id==16)run<0,0,1,false,true,false,true>(p,in,out,tmp);
    if constexpr(id==17)run<4,0,0,true,true,false,true>(p,in,out,tmp);
    if constexpr(id==18)run<4,0,1,true,true,false,true>(p,in,out,tmp);
    if constexpr(id==19)run<1,2,1,false,true,false,true>(p,in,out,tmp);
    if constexpr(id==20)run<0,0,1,false,true,true,true>(p,in,out,tmp);
    if constexpr(id==21){
        for(size_t g=0;g<p.rows;g+=64){
            half<0,0,0>(p,in,tmp,g,g+64);
            half<32,0,0>(p,in,tmp+128*p.stride,g,g+64);
        }
        _mm_sfence(); inner<true>(p,tmp,out);
    }
    if constexpr(id==22){Carry q{};outer(p,in,tmp);scan<1,true,false,true>(p,tmp,out,q,0,256);_mm_sfence();}
}
