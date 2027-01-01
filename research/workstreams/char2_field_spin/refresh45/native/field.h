#pragma once
#include <immintrin.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <stdexcept>
#include <vector>

struct alignas(16) Rec { uint32_t v[4]; };
namespace raw {
using V=__m512i;
using Key=Rec;
using U=uint32_t;
#define HOT inline __attribute__((always_inline))
#define PHASE __attribute__((noinline,noclone))

template<int N,typename F> HOT void fixed(F f) {
    [&]<int... I>(std::integer_sequence<int,I...>) __attribute__((always_inline)){
        (f(std::integral_constant<int,I>{}),...);
    }(std::make_integer_sequence<int,N>{});
}

constexpr U byte(U a,U b){
    U t=0;
    for(;b;b>>=1){
        if(b&1)t^=a;
        a=(a<<1)^(a&128?283:0);
    }
    return t;
}
constexpr U inv(U x){
    U a=1;
    for(int i=0;i<7;++i){x=byte(x,x);a=byte(a,x);}
    return a;
}
constexpr U half(U a,U b){
    U hi=byte(a>>8,b>>8),lo=byte(a&255,b&255);
    return lo^byte(32,hi)^((byte((a^(a>>8))&255,(b^(b>>8))&255)^lo)<<8);
}
constexpr U word(U a,U b){
    U hi=half(a>>16,b>>16),lo=half(a&65535,b&65535);
    return lo^half(0x2000,hi)^((half((a^(a>>16))&65535,(b^(b>>16))&65535)^lo)<<16);
}
constexpr bool traceOne(){
    U x=0x2000,t=0;
    for(int i=0;i<16;++i){t^=x;x=half(x,x);}
    return t==1;
}
static_assert(traceOne());
struct Tables {
    U roots[256]{};
    U pair[256]{};
    U coeff[7][256]{};
    alignas(64) V H[2][6][8];
    Key tab[4][256]{};
    static U sub(int j,int x,bool inner){
        constexpr int order[]={0,3,1,2,4,5};
        U a=1,b=1;
        for(int i=0;i<(1<<j);++i){
            int t=i;
            if(inner)t=(i&~14)|((i&2)<<2)|((i&12)>>1);
            a=byte(a,x^t);
            b=byte(b,(1<<(inner?order[j]:j))^t);
        }
        return byte(a,inv(b));
    }
    Tables(){
        for(U y=0;y<65536;y+=2){
            U a=half(y,y)^y;
            if(a<256)roots[a]=y;
        }
        for(int x=0;x<256;++x){
            U y=roots[x];
            pair[x]=((y&255)^(((y^(y>>8))&255)<<8))|((byte(32,y>>8)^(y&0xff00))<<16);
            if((half(roots[x],roots[x])^roots[x])!=U(x))throw std::logic_error("root");
            for(int j=0;j<7;++j)coeff[j][x]=sub(j,x,false);
            for(int a=0;a<4;++a)for(int r=0;r<4;++r)for(int i=0;i<4;++i){
                U col=word(U(x)<<(8*a),1u<<(8*((i+r)&3)));
                tab[a][x].v[r]|=col&(255u<<(i*8));
            }
        }
        for(int dir=0;dir<2;++dir)for(int j=0;j<6;++j)for(int i=0;i<8;++i){
            alignas(64) unsigned char v[64];
            int bit=1<<(j<2?j:j-2);
            int reg=(i%bit)+2*(i/bit)*bit;
            for(int k=0;k<4;++k){
                int z=j<2?(reg/2*8+reg%2+2*k):(reg/4*16+reg%4*2+k/2*8+k%2);
                std::memset(v+k*16,sub(j,z+64*dir,true),16);
            }
            H[dir][j][i]=_mm512_load_si512(v);
        }
    }
    Key key(U x) const {
        Key t{};
        for(int i=0;i<4;++i)for(int j=0;j<4;++j)t.v[j]^=tab[i][(x>>(8*i))&255].v[j];
        return t;
    }
};
HOT V mul(V x,V y){return _mm512_gf2p8mul_epi8(x,y);}
HOT V scale8(V x,U c){return mul(x,_mm512_set1_epi8(c));}
HOT V scale16(V x,U y){
    V a=_mm512_set1_epi16(y);
    V b=_mm512_set1_epi16(y>>16);
    return mul(x,a)^
        mul(_mm512_shldi_epi16(x,x,8),b);
}
HOT V scaled(V x,const Key* key){
    V p=_mm512_load_si512(key);
    auto m=[&](V v,int i){return mul(v,_mm512_shuffle_epi8(p,_mm512_set1_epi32(0x03020100+i*0x04040404)));};
    return m(x,0)^m(_mm512_ror_epi32(x,8),1)^m(_mm512_ror_epi32(x,16),2)^m(_mm512_ror_epi32(x,24),3);
}
HOT void transpose(V& a,V& b,V& c,V& d){
    V p=_mm512_shuffle_i32x4(a,b,0x44),q=_mm512_shuffle_i32x4(a,b,0xee);
    V r=_mm512_shuffle_i32x4(c,d,0x44),s=_mm512_shuffle_i32x4(c,d,0xee);
    a=_mm512_shuffle_i32x4(p,r,0x88);b=_mm512_shuffle_i32x4(p,r,0xdd);
    c=_mm512_shuffle_i32x4(q,s,0x88);d=_mm512_shuffle_i32x4(q,s,0xdd);
}
}
