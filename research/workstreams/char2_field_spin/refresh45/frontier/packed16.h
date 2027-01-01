#pragma once
#include "field.h"
#include <chrono>

namespace raw {
extern "C" {
using Hand=void(const Rec*,Rec*,const void*,const uint16_t*,long,const V*,V*,const Rec*);
Hand carry0,carry2,carry3;
void fft0(const Rec*,V*);
void fft128(const Rec*,V*);
void emit8(const V*,const void*,Rec*,long,const void*);
}
inline uint64_t mtx(U v){
    uint64_t x=0;
    for(int j=0;j<8;++j)for(int i=0;i<8;++i)x|=uint64_t((byte(v,1<<j)>>i)&1)<<(8*(7-i)+j);
    return x;
}
struct Tw {uint64_t c[3];U y[4];};
static_assert(sizeof(Tw)==40);

constexpr int O=REGIONS,W=WIDTH,S=W/2,Tile=O/64;
static_assert((O==256||O==512)&&(W==64||W==128));
constexpr int base(int r,int R){return (r/Tile)*Tile*R+(r%Tile)*(32/Tile);}
constexpr int lane(int g){return O==512?g%4:(g%8)/2+4*(g&1);}
struct Packed16{
    // All data arrays are disjoint, caller owned and 64-byte aligned.
    int R;
    U *producer,*refresh;
    uint16_t *index;
    alignas(64) Tw w[64];
    alignas(64) V H[2][6][8]{};

    static U key(U x){
        if(!x||x>65535)throw std::invalid_argument("coefficient");
        U a=x&255,b=x>>8;
        return a|((a^b)<<8)|(byte(32,b)<<16)|(b<<24);
    }
    Packed16(int groups,const Tables& t,const U* outer,const U* d1,const U* d2,
             const uint16_t* route,U* a,U* b,uint16_t* idx):
        R(groups),producer(a),refresh(b),index(idx){
        if(R<W||R>2097152/O||R%W)throw std::invalid_argument("groups");
        const int N=O*R;
        for(int i=0;i<N/2;++i){
            int j=i/S*W+(i%S)/8*8+(i&1)*4+(i%8)/2;
            refresh[j]=key(d1[i]);
            refresh[j+S]=key(d2[i]);
        }
        constexpr int batch=32/Tile;
        for(int i=0;i<N;++i){
            int g=i%R,r=i/R;
            int at=(r/(O/2))*(N/2)+(g/batch)*1024+(r%(O/2))*batch+lane(g);
            producer[at]=key(outer[i]);
            int p=route[i];
            if(p>=R)throw std::invalid_argument("route");
            index[i]=2*((p/batch)*32+lane(p));
        }
        for(int dir=0;dir<2;++dir)for(int j=0;j<(W==128?6:5);++j)for(int i=0;i<W/16;++i){
            alignas(64) unsigned char v[64];
            int bit=1<<(j<2?j:j-2);
            int reg=(i%bit)+2*(i/bit)*bit;
            for(int k=0;k<4;++k){
                int z=j<2?(reg/2*8+reg%2+2*k):(reg/4*16+reg%4*2+k/2*8+k%2);
                std::memset(v+k*16,Tables::sub(j,z+S*dir,true),16);
            }
            H[dir][j][i]=_mm512_load_si512(v);
        }
        for(int j=0;j<64;++j){
            int i=j*4;
            w[j]={{mtx(t.coeff[1][i]),mtx(t.coeff[0][i]),mtx(t.coeff[0][i+2])},
                  {t.pair[i],t.pair[i+1],t.pair[i+2],t.pair[i+3]}};
        }
    }
    PHASE void expand(const Rec* in,Rec* tmp,int side) const {
        alignas(64) V buf[256];
        for(int g=0;g<R;g+=32/Tile){
            if(side)fft128(in+O/2*g,buf);
            else fft0(in+O/2*g,buf);
            emit8(buf,producer+(side*R+g)*(O/2),tmp+Tile*g,16*Tile*R,w+side*32);
        }
    }
    template<Hand* scan=carry2, bool split=false>
    double encode(const Rec* in,Rec* tmp,Rec* out) const {
        using Clock=std::chrono::steady_clock;
        alignas(64) V carry[W/8]{};
        double part=0;
        for(int side=0;side<2;++side){
            Clock::time_point start;
            if constexpr(split)start=Clock::now();
            expand(in,tmp,side);
            _mm_sfence();
            if constexpr(split)part+=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
            for(int j=0;j<O/2;++j){
                int o=(side*(O/2)+j)*R;
                scan(tmp+base(j,R),out+o,refresh+o,index+o,R,&H[0][0][0],
                     carry,tmp+base((j+1)%(O/2),R));
            }
        }
        _mm_sfence();
        return part;
    }
};

}
