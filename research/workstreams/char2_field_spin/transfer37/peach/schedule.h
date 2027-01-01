#pragma once
// Native four-record kernel for the pinned independent-record configuration.
// Each route entry stores an offset in 8-byte words. The addresses stay 16-byte aligned.
static_assert(HDGROUP_INNER==5 && HDGROUP_NATIVE_OUTPUT && !HDGROUP_PACKET_ROUTE);
namespace peach {
using V=__m512i;
using hd::normalized;
using U=uint16_t;
#define INL inline __attribute__((always_inline))
INL V load(const B* src,const U* ix){
    auto read=[&](int k){
        auto bytes=reinterpret_cast<const char*>(src);
        return _mm_load_si128(reinterpret_cast<const __m128i*>(bytes+size_t(ix[k])*8));
    };
    V v=_mm512_castsi128_si512(read(0));
    v=_mm512_inserti32x4(v,read(1),1);
    v=_mm512_inserti32x4(v,read(2),2);
    return _mm512_inserti32x4(v,read(3),3);
}

template<unsigned off,bool nt>
INL void step(const B* src,const U* route,B* y,const sr::State& q,sr::State& fb){
    using K=c2::hdbw::detail::Kind;
    constexpr auto t=normalized(1,off);
    V a=q.values[0],b=q.values[1],c=q.values[2],d=q.values[3];
    sr::affinePair<t,K::Forward>(a,c);sr::affinePair<t,K::Forward>(b,d);
    sr::affinePair<off,K::Forward>(a,b);sr::affinePair<off+2,K::Forward>(c,d);
    V j=load(src,route+off*4),k=load(src,route+off*4+4);
    V l=load(src,route+off*4+8),m=load(src,route+off*4+12);
    a^=j; b^=k; c^=l; d^=m;
    V* dst=reinterpret_cast<V*>(y+off*4);
    if constexpr(nt){
        _mm512_stream_si512(dst,a);_mm512_stream_si512(dst+1,b);
        _mm512_stream_si512(dst+2,c);_mm512_stream_si512(dst+3,d);
    }else{dst[0]=a;dst[1]=b;dst[2]=c;dst[3]=d;}
    sr::affinePair<off,K::ForwardTranspose>(a,b);sr::affinePair<off+2,K::ForwardTranspose>(c,d);
    sr::affinePair<t,K::ForwardTranspose>(a,c);sr::affinePair<t,K::ForwardTranspose>(b,d);
    if constexpr(off==0){fb.values[0]=a;fb.values[1]=b;fb.values[2]=c;fb.values[3]=d;}
    else{fb.values[0]^=a;fb.values[1]^=b;fb.values[2]^=c;fb.values[3]^=d;}
}

template<bool nt>
HD35_NOINLINE void scan(const P& p,const U* route,const B* tmp,B* out){
    sr::State q{};
    for(unsigned region=0;region!=256;++region){
        const B* src=tmp+region*p.stride;
        const B* pf=region+1<256?src+p.stride:src;
        for(size_t j=0;j!=p.rows;j+=64){
            for(unsigned h=0;h!=16;++h)
                _mm_prefetch(reinterpret_cast<const char*>(pf+j)+64*h,_MM_HINT_T1);
            const auto i=region*p.rows+j;
            sr::State fb;
            step<0,nt>(src,route+i,out+i,q,fb);
            step<4,nt>(src,route+i,out+i,q,fb);
            step<8,nt>(src,route+i,out+i,q,fb);
            step<12,nt>(src,route+i,out+i,q,fb);
            hd::finishStriped(q,fb,p.stripedRefresh[i/64]);
        }
    }
    if constexpr(nt)_mm_sfence();
}

#undef INL
}

// IDs 0..3 cross the route representation with two streaming tile sizes.
// IDs 4..6 use cached scratch. ID 7 caches the output only.
template<int id> constexpr bool usesWords=(id==1||id==3||id==6||id==7);
template<int id> HD35_NOINLINE static void encode(const P& p,const B* in,B* out,B* tmp){
    constexpr bool stream=(id<4||id==7);
    constexpr unsigned tile=(id==2||id==3)?32:(id==5||id==6)?4:64;
    if constexpr(stream&&tile==64)outer(p,in,tmp);
    else hd::forward<4,stream,tile>(p.k,p.stride,in,tmp,p.preparedBefore.data(),nullptr);
    if constexpr(usesWords<id>)peach::scan<id!=7>(p,p.stripedRoute.data(),tmp,out);
    else inner<true>(p,tmp,out);
}
