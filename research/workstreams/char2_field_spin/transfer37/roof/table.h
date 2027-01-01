#pragma once
#include <cstddef>

// scanAsm reads 19 contiguous 64-byte vectors. Build once per process.
inline void initTable(__m512i* table){
    using R=sr::ByteDiagonalRefresh;
    static_assert(HD_SUMRANK_BYTE_KEYS && HDGROUP_FUSE_REFRESH && !HDGROUP_XOR_REFRESH);
    static_assert(sizeof(R)==32 && offsetof(R,before)==0 && offsetof(R,after)==16);
    using c2::hdbw::detail::normalized;
    static_assert(normalized(1,0)==0 && normalized(1,4)==6);
    auto matrix=[](unsigned a,unsigned b,unsigned c,unsigned d){
        using c2::rs8AffineMatrix;
        return _mm512_setr_epi64(rs8AffineMatrix(a),rs8AffineMatrix(a),
                                rs8AffineMatrix(b),rs8AffineMatrix(b),
                                rs8AffineMatrix(c),rs8AffineMatrix(c),
                                rs8AffineMatrix(d),rs8AffineMatrix(d));
    };
    auto striped=[&](unsigned l,unsigned off){
        return matrix(normalized(l,off),normalized(l,off+4),
                      normalized(l,off+8),normalized(l,off+12));
    };
    for(unsigned i=0;i<7;++i)table[i]=_mm512_set1_epi64(c2::rs8AffineMatrix(2*i+2));
    table[7]=_mm512_set1_epi64(c2::rs8AffineMatrix(normalized(1,8)));
    table[8]=_mm512_set1_epi64(c2::rs8AffineMatrix(normalized(1,12)));
    table[9]=_mm512_setr_epi64(0,0,0x0101010101010101LL,0x0101010101010101LL,
        0x0202020202020202LL,0x0202020202020202LL,0x0303030303030303LL,0x0303030303030303LL);
    table[10]=striped(0,0);
    table[11]=striped(0,2);
    table[12]=striped(1,0);
    constexpr auto u=normalized(2,0),v=normalized(2,8);
    table[13]=matrix(u,u,v,v);
    table[14]=_mm512_set1_epi64(c2::rs8AffineMatrix(normalized(3,16)));
    constexpr auto f=normalized(2,16),g=normalized(2,24);
    table[15]=matrix(f,f^1,g,g^1);
    table[16]=striped(1,16);
    table[17]=striped(0,16);
    table[18]=striped(0,18);
}
