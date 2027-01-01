#pragma once
#include <immintrin.h>
#include <cstring>
#ifndef __AVX512F__
// Only the subset instantiated by h4 + byte Toeplitz. Retain the exact
// four-record indexing and schedule, using two independent YMM halves.
namespace split {
#define SI inline __attribute__((always_inline))
SI __m256i lo(__m512i x){__m256i y;__builtin_memcpy(&y,&x,32);return y;}
SI __m256i hi(__m512i x){__m256i y;__builtin_memcpy(&y,(char*)&x+32,32);return y;}
SI __m512i cat(__m256i a,__m256i b){__m512i z;__builtin_memcpy(&z,&a,32);__builtin_memcpy((char*)&z+32,&b,32);return z;}
SI __m512i twice(__m256i a){return cat(a,a);}
SI __m512i load(const void* p){__m512i z;__builtin_memcpy(&z,p,64);return z;}
SI void store(void* p,__m512i x){__builtin_memcpy(p,&x,64);}
SI void nt(void* p,__m512i x){_mm256_stream_si256((__m256i*)p,lo(x));_mm256_stream_si256((__m256i*)p+1,hi(x));}
SI __m512i mul(__m512i a,__m512i b){return cat(_mm256_gf2p8mul_epi8(lo(a),lo(b)),_mm256_gf2p8mul_epi8(hi(a),hi(b)));}
SI __m512i affine(__m512i a,__m512i b){return cat(_mm256_gf2p8affine_epi64_epi8(lo(a),lo(b),0),_mm256_gf2p8affine_epi64_epi8(hi(a),hi(b),0));}
SI __m512i shuf(__m512i a,__m512i b){return cat(_mm256_shuffle_epi8(lo(a),lo(b)),_mm256_shuffle_epi8(hi(a),hi(b)));}
template<int S> SI __m512i shuffle(__m512i a,__m512i b){
    return __builtin_shufflevector(a,b,2*(S&3),2*(S&3)+1,2*((S>>2)&3),2*((S>>2)&3)+1,
        8+2*((S>>4)&3),9+2*((S>>4)&3),8+2*((S>>6)&3),9+2*((S>>6)&3));}
template<int J> SI __m512i insert(__m512i a,__m128i b){if constexpr(J<2)return cat(_mm256_inserti128_si256(lo(a),b,J),hi(a));else return cat(lo(a),_mm256_inserti128_si256(hi(a),b,J-2));}
template<int M> SI __m512i select(__m512i a,__m512i b){
    const __m512i mask={-(M&1LL),-((M>>1)&1LL),-((M>>2)&1LL),-((M>>3)&1LL),-((M>>4)&1LL),-((M>>5)&1LL),-((M>>6)&1LL),-((M>>7)&1LL)};
    return a^((a^b)&mask);}
#undef SI
}
#undef _mm512_inserti32x4
#undef _mm512_shuffle_i32x4
#undef _mm512_gf2p8affine_epi64_epi8
#undef _mm512_setr_epi64
#define _mm512_loadu_si512 split::load
#define _mm512_load_si512 split::load
#define _mm512_storeu_si512 split::store
#define _mm512_store_si512 split::store
#define _mm512_stream_si512 split::nt
inline __attribute__((always_inline)) __m512i split_xor(__m512i a,__m512i b){return a^b;}
#define _mm512_xor_si512 split_xor
#define _mm512_mask_xor_epi64(src,m,...) split::select<(m)>((src),split_xor(__VA_ARGS__))
#define _mm512_gf2p8mul_epi8 split::mul
#define _mm512_gf2p8affine_epi64_epi8(a,b,n) split::affine((a),(b))
#define _mm512_set1_epi8(...) split::twice(_mm256_set1_epi8(__VA_ARGS__))
#define _mm512_set1_epi32(...) split::twice(_mm256_set1_epi32(__VA_ARGS__))
#define _mm512_set1_epi64(...) split::twice(_mm256_set1_epi64x(__VA_ARGS__))
#define _mm512_setr_epi64(a,b,c,d,e,f,g,h) split::cat(_mm256_setr_epi64x(a,b,c,d),_mm256_setr_epi64x(e,f,g,h))
#define _mm512_shuffle_epi8 split::shuf
#define _mm512_shuffle_i32x4(a,b,s) split::shuffle<(s)>((a),(b))
#define _mm512_castsi128_si512(x) split::cat(_mm256_zextsi128_si256(x),_mm256_setzero_si256())
#define _mm512_inserti32x4(a,b,j) split::insert<(j)>((a),(b))
// Used only to check the four-lane schedule without AVX-512.
#ifdef CHECK_WIDE
#define _mm512_castsi256_si512(a) split::cat((a),_mm256_setzero_si256())
#define _mm512_inserti64x4(a,b,j) split::cat(split::lo(a),(b))
#endif
#endif
