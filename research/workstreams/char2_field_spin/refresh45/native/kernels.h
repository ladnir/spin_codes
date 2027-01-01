#pragma once
#include "field.h"
namespace raw {
#ifndef TILE
#define TILE 8
#endif
constexpr int tile=TILE;
static_assert(tile>=2 && tile<=16 && !(tile&(tile-1)));
HOT int base(int i,int R){return i/tile*tile*R+(i%tile)*4;}
template<int J> HOT void outerLevel(V* p,const Tables& t,int coset){
    constexpr int half=1<<J;
    for(int i=0;i<128;i+=half*2){
        V z=_mm512_set1_epi8(t.coeff[J][coset+i]);
        #pragma GCC unroll 8
        for(int k=i;k<i+half;++k){
            p[k]^=mul(z,p[k+half]);
            p[k+half]^=p[k];
        }
    }
}
template<bool stream> HOT void put(Rec* p,V v){
    if constexpr(stream)_mm512_stream_si512((V*)p,v);
    else _mm512_store_si512(p,v);
}
template<bool stream> PHASE void produce(const Rec* __restrict in,Rec* __restrict scratch,
                          const Key* __restrict keys,int R,const Tables& t,int coset){
    for(int g=0;g<R;g+=4){
        alignas(64) V rows[2][128];
        fixed<2>([&](auto side){
            V *p=rows[side];
            for(int i=0;i<128;i+=4){
                auto get=[&](int j){return _mm512_load_si512(in+256*(g+j)+128*side+i);};
                V a=get(0),b=get(1),c=get(2),d=get(3);
                transpose(a,b,c,d);
                p[i]=a;p[i+1]=b;p[i+2]=c;p[i+3]=d;
            }
            fixed<7>([&](auto j){outerLevel<6-j>(p,t,coset);});
        });
        const Key* q=keys+256*g;
        #pragma GCC unroll 4
        for(int i=0;i<128;++i){
            int o=base(2*i,R)+g*tile;
            V y=rows[0][i]^scale16(rows[1][i],t.pair[i+coset]);
            put<stream>(scratch+o,scaled(y,q+i*8));
            put<stream>(scratch+o+4,scaled(y^rows[1][i],q+i*8+4));
        }
    }
}
template<int j,bool forward> HOT void step(V* p,const Tables& t){
    constexpr int bit=1<<(j<2?j:j-2);
    fixed<8>([&](auto i){
        constexpr int a=i%bit+2*(i/bit)*bit;
        if constexpr(!forward)p[a+bit]^=p[a];
        p[a]^=mul(t.H[forward][j][i],p[a+bit]);
        if constexpr(forward)p[a+bit]^=p[a];
    });
}
HOT void flip(V *p){
    fixed<4>([&](auto i){transpose(p[i*4],p[i*4+1],p[i*4+2],p[i*4+3]);});
}
HOT void refresh(V* s,const Key* k1,const Key* k2,const Tables& t){
    fixed<16>([&](auto i){s[i]=scaled(s[i],k1+4*i);});
    step<0,false>(s,t);step<1,false>(s,t);flip(s);
    step<2,false>(s,t);step<3,false>(s,t);step<4,false>(s,t);
    fixed<8>([&](auto i){
        V v=mul(s[i]^s[i+8],t.H[1][5][i]);
        s[i]^=v;s[i+8]^=v;
    });
    step<4,true>(s,t);step<3,true>(s,t);step<2,true>(s,t);
    flip(s);step<1,true>(s,t);step<0,true>(s,t);
    fixed<16>([&](auto i){s[i]=scaled(s[i],k2+4*i);});
}

HOT V join(const Rec *x,const uint16_t *r){
    V v=_mm512_castsi128_si512(_mm_load_si128((const __m128i*)(x+r[0])));
    v=_mm512_inserti32x4(v,_mm_load_si128((const __m128i*)(x+r[4])),1);
    v=_mm512_inserti32x4(v,_mm_load_si128((const __m128i*)(x+r[8])),2);
    return _mm512_inserti32x4(v,_mm_load_si128((const __m128i*)(x+r[12])),3);
}
template<bool stream,int ahead> PHASE void scan(const Rec* __restrict scratch, Rec* __restrict out,
      const Key* __restrict keys,const uint16_t* __restrict route,int R,const Tables& t,V* __restrict carry){
    V s[16];
    fixed<16>([&](auto i){s[i]=carry[i];});
    for(int region=0;region<256;++region){
        for(int j=0;j<R;j+=128){
            int o=region*R+j;
            const uint16_t* r=route+o;
            const Rec* x=scratch+base(region,R);
            if constexpr(ahead){
                if(j+ahead<R){
                    for(int k=0;k<128;k+=4)__builtin_prefetch(x+r[k+ahead],0,3);
                }else if(region+1<256){
                    for(int k=0;k<128;k+=4)__builtin_prefetch(scratch+base(region+1,R)+r[k+ahead],0,3);
                }
            }
            fixed<8>([&](auto i){
                const auto *ri=r+16*i;
                V a=join(x,ri),b=join(x,ri+1),c=join(x,ri+2),d=join(x,ri+3);
                V u=s[2*i],v=s[2*i+1],w=scale8(u^v,2),f=scale8(c^d,2);
                a^=u;b^=v;
                s[2*i]=a^c^f;s[2*i+1]=b^d^f;
                c^=u^w;d^=v^w;
                transpose(a,b,c,d);
                Rec* y=out+o+16*i;
                put<stream>(y,a);put<stream>(y+4,b);put<stream>(y+8,c);put<stream>(y+12,d);
            });
            refresh(s,keys+o,keys+o+64,t);
        }
    }
    fixed<16>([&](auto i){carry[i]=s[i];});
}
}
