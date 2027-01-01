#pragma once
#include "kernels.h"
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

struct Packed45{
    // Caller owns buffers. Extra 64 bytes per packed table allow the final
    // unaligned VPERMB to read a full vector. Input, scratch and output
    // require 64-byte alignment and disjoint storage.
    int R;
    uint8_t *producer,*refresh;
    uint16_t *index;
    alignas(64) Tw w[64];

    Packed45(int groups,const Tables& t,const U* outer,const U* d1,const U* d2,
             const uint16_t* route,uint8_t* a,uint8_t* b,uint16_t* idx):
        R(groups),producer(a),refresh(b),index(idx){
        if(R<128||R>4096||R%128)throw std::invalid_argument("groups");
        const int N=512*R;
        for(int side=0;side<2;++side){
            U basis[4]={1,256,65536,16777216};
            if(side){basis[1]^=1;basis[2]^=1;basis[3]=word(basis[1],basis[2]);}
            U factor[9];
            for(int i=0;i<4;++i)for(int j=0;j<4;++j)
                factor[(i&1)+(j&1)+3*(i/2+j/2)]=word(basis[i],basis[j]);
            uint8_t tab[4][256][9];
            for(int j=0;j<4;++j)for(U c=0;c<256;++c)for(int k=0;k<9;++k)
                tab[j][c][k]=word(c<<(8*j),factor[k])>>24;
            auto put=[&](uint8_t* p,U v){
                for(int k=0;k<9;++k)p[k]=tab[0][v&255][k]^tab[1][(v>>8)&255][k]^tab[2][(v>>16)&255][k]^tab[3][v>>24][k];
            };
            for(int i=0;i<N/2;++i){
                int j=i/64*128+(i%64)/8*8+(i&1)*4+(i%8)/2;
                put(refresh+9*(j+64*side),side?d2[i]:d1[i]);
            }
            if(side==0)for(int i=0;i<N;++i){
                int g=i%R,r=i/R;
                int at=(r/256)*256*R+(g/4)*1024+(r%256)*4+(g%4);
                put(producer+9*at,outer[i]);
            }
        }
        for(int i=0;i<N;i++)index[i]=2*((route[i]&~3)*8+(route[i]&3));
        for(int j=0;j<64;++j){
            int i=j*4;
            w[j]={{mtx(t.coeff[1][i]),mtx(t.coeff[0][i]),mtx(t.coeff[0][i+2])},
                  {t.pair[i],t.pair[i+1],t.pair[i+2],t.pair[i+3]}};
        }
    }
    PHASE void expand(const Rec* in,Rec* tmp,int side) const {
        alignas(64) V buf[256];
        for(int g=0;g<R;g+=4){
            if(side)fft128(in+256*g,buf);
            else fft0(in+256*g,buf);
            emit8(buf,producer+9*(side*256*R+g*256),tmp+8*g,128*R,w+side*32);
        }
    }
    template<Hand* scan=carry2, bool split=false>
    double encode(const Tables& t,const Rec* in,Rec* tmp,Rec* out) const {
        using Clock=std::chrono::steady_clock;
        alignas(64) V carry[16]{};
        double part=0;
        for(int side=0;side<2;++side){
            Clock::time_point start;
            if constexpr(split)start=Clock::now();
            expand(in,tmp,side);
            _mm_sfence();
            if constexpr(split)part+=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
            for(int j=0;j<256;++j){
                int o=(side*256+j)*R;
                scan(tmp+base(j,R),out+o,refresh+9*o,index+o,R,&t.H[0][0][0],
                     carry,tmp+base((j+1)%256,R));
            }
        }
        _mm_sfence();
        return part;
    }
};
static_assert(tile==8);
}
