// Forward RS8 outer: the exact binary transpose of the tuned transposed outer
// in Fast.cpp. Each linear step is replaced by its adjoint: the message
// unpack inverts storePair, the parity network is transposed, each GF(2^32)
// column map applies the transposed flat9 tower circuit with adjoint byte
// multiplications (GFNI affine matrices prepared at setup), and the column
// unpack inverts packEight. The aligned streaming path for 128-bit
// records scatters directly to inner order. Other paths use scratch planes.
#include "Rs8.h"
#include "Field.h"
#include "../packet/PacketInnerFast.h"
#include <utility>

namespace spin::detail::rs8 {
namespace {
using packet::fast::unpackIndex;

constexpr std::uint64_t transposeAffine(std::uint64_t m) {
    std::uint64_t result=0;
    for(unsigned i=0;i<8;++i) for(unsigned j=0;j<8;++j)
        result|=((m>>(8*(7-i)+j))&1ULL)<<(8*(7-j)+i);
    return result;
}
// Transposes of the parity network's adjoint nibble multiplications.
constexpr std::uint64_t m6t=transposeAffine(0x060c0b0560c0b050ULL);
constexpr std::uint64_t m8t=transposeAffine(0x0803060c803060c0ULL);

// Load every physical cache line once even for wide records; lane
// separation is register-local.
template<unsigned L> struct Quads { __m512i v[L]; };
template<unsigned L> static SPIN_FORCEINLINE Quads<L> loadQuads(const Block* input) {
    if constexpr(L==1) return {{_mm512_loadu_si512(input)}};
    else if constexpr(L==2) {
        const auto a=_mm512_loadu_si512(input),b=_mm512_loadu_si512(input+4);
        return {{_mm512_shuffle_i32x4(a,b,0x88),_mm512_shuffle_i32x4(a,b,0xdd)}};
    } else {
        const auto a=_mm512_loadu_si512(input),b=_mm512_loadu_si512(input+4);
        const auto c=_mm512_loadu_si512(input+8),d=_mm512_loadu_si512(input+12);
        const auto ab0=_mm512_shuffle_i32x4(a,b,0x44),ab1=_mm512_shuffle_i32x4(a,b,0xee);
        const auto cd0=_mm512_shuffle_i32x4(c,d,0x44),cd1=_mm512_shuffle_i32x4(c,d,0xee);
        return {{_mm512_shuffle_i32x4(ab0,cd0,0x88),_mm512_shuffle_i32x4(ab0,cd0,0xdd),
                 _mm512_shuffle_i32x4(ab1,cd1,0x88),_mm512_shuffle_i32x4(ab1,cd1,0xdd)}};
    }
}
template<unsigned L> struct alignas(64) Packed { __m512i v[L][64]; };

// Inverse of storePair<Symbol=S,Plane=P>: message blocks 16P+4S.. and
// 16(P+1)+4S.. become packed systematic column S at planes P and P+1.
template<unsigned S,unsigned P>
static SPIN_FORCEINLINE void packMessage(__m512i x,__m512i y,__m512i* packed) {
    const auto basis=_mm512_set1_epi64(0x0102040810204080ULL);
    packed[8*S+P]=_mm512_gf2p8affine_epi64_epi8(basis,_mm512_permutex2var_epi8(x,_mm512_setr_epi64(0x0010203040506070ULL,0x0111213141516171ULL,0x0212223242526272ULL,0x0313233343536373ULL,0x0414243444546474ULL,0x0515253545556575ULL,0x0616263646566676ULL,0x0717273747576777ULL),y),0);
    packed[8*S+P+1]=_mm512_gf2p8affine_epi64_epi8(basis,_mm512_permutex2var_epi8(x,_mm512_setr_epi64(0x0818283848586878ULL,0x0919293949596979ULL,0x0a1a2a3a4a5a6a7aULL,0x0b1b2b3b4b5b6b7bULL,0x0c1c2c3c4c5c6c7cULL,0x0d1d2d3d4d5d6d7dULL,0x0e1e2e3e4e5e6e7eULL,0x0f1f2f3f4f5f6f7fULL),y),0);
}
// Packs record lanes First+Lane of L-lane records into packed[Lane].
template<unsigned S,unsigned P,unsigned L,unsigned First,unsigned C,unsigned... Lane>
static SPIN_FORCEINLINE void packLanes(const Block* input,Packed<C>& packed,
    std::integer_sequence<unsigned,Lane...>) {
    const auto x=loadQuads<L>(input+L*(16*P+4*S));
    const auto y=loadQuads<L>(input+L*(16*(P+1)+4*S));
    (packMessage<S,P>(x.v[First+Lane],y.v[First+Lane],packed.v[Lane]),...);
}

// Transpose of parityValues<Plane>: systematic columns 0..3 at this plane
// produce parity columns 4..7.
template<unsigned Plane>
static SPIN_FORCEINLINE void parityForward(__m512i* packed) {
    const auto m6=_mm512_set1_epi64(std::int64_t(m6t));
    const auto m8=_mm512_set1_epi64(std::int64_t(m8t));
    auto y0=packed[0+Plane],y1=packed[8+Plane],y2=packed[16+Plane],y3=packed[24+Plane];
    // Reverse of: y0^=y1; y2^=y3; y0^=y2; y1^=y3.
    y3=_mm512_xor_si512(y3,y1);y2=_mm512_xor_si512(y2,y0);
    y3=_mm512_xor_si512(y3,y2);y1=_mm512_xor_si512(y1,y0);
    // Adjoint of y0=x0, y1=x1+A8x0, y2=x2+A6x0, y3=x3+x0+A6x0+A6x1+A8x2.
    auto x0=_mm512_ternarylogic_epi64(y0,y3,
        _mm512_gf2p8affine_epi64_epi8(y1,m8,0),0x96);
    x0=_mm512_ternarylogic_epi64(x0,
        _mm512_gf2p8affine_epi64_epi8(y2,m6,0),
        _mm512_gf2p8affine_epi64_epi8(y3,m6,0),0x96);
    auto x1=_mm512_xor_si512(y1,_mm512_gf2p8affine_epi64_epi8(y3,m6,0));
    auto x2=_mm512_xor_si512(y2,_mm512_gf2p8affine_epi64_epi8(y3,m8,0));
    auto x3=y3;
    // Reverse of: x0^=x1; x2^=x3; x0^=x2; x1^=x3.
    x3=_mm512_xor_si512(x3,x1);x2=_mm512_xor_si512(x2,x0);
    x3=_mm512_xor_si512(x3,x2);x1=_mm512_xor_si512(x1,x0);
    packed[32+Plane]=x0;packed[40+Plane]=x1;packed[48+Plane]=x2;packed[56+Plane]=x3;
}
static SPIN_FORCEINLINE void parityPlanes(__m512i* packed) {
    parityForward<0>(packed);parityForward<1>(packed);parityForward<2>(packed);parityForward<3>(packed);
    parityForward<4>(packed);parityForward<5>(packed);parityForward<6>(packed);parityForward<7>(packed);
}

static SPIN_FORCEINLINE __m512i applyAffine(__m512i x,const __m512i& matrix) {
    return _mm512_gf2p8affine_epi64_epi8(x,matrix,0);
}
#if defined(__GNUC__) && !defined(__clang__)
// GCC materializes nine broadcasts per column. The memory operand lets
// GFNI broadcast its own matrix and frees the vector registers for data.
static SPIN_FORCEINLINE __m512i applyAffine(__m512i x,const std::uint64_t& matrix) {
    __m512i out;
    __asm__("vgf2p8affineqb {$0, %2%{1to8%}, %1, %0|%0, %1, %2%{1to8%}, 0}"
            : "=v"(out) : "v"(x), "m"(matrix));
    return out;
}
#endif
// Transposed flat9: the adjoint of the column multiplication by c.
template<class Matrix>
static SPIN_FORCEINLINE void flat9Adjoint(__m512i& x0,__m512i& x1,__m512i& x2,__m512i& x3,
    const Matrix* m) {
    const auto y0=x0,y1=x1,y2=x2,y3=x3;
    const auto y01=_mm512_xor_si512(y0,y1),y23=_mm512_xor_si512(y2,y3);
    const auto a0=applyAffine(_mm512_xor_si512(y01,y23),m[0]);
    const auto a1=applyAffine(_mm512_xor_si512(y0,y2),m[1]);
    const auto a2=applyAffine(_mm512_xor_si512(y1,y3),m[2]);
    const auto a3=applyAffine(y01,m[3]);
    const auto a4=applyAffine(y0,m[4]);
    const auto a5=applyAffine(y1,m[5]);
    const auto a6=applyAffine(y23,m[6]);
    const auto a7=applyAffine(y2,m[7]);
    const auto a8=applyAffine(y3,m[8]);
    const auto s68=_mm512_xor_si512(a6,a8),s78=_mm512_xor_si512(a7,a8);
    x0=_mm512_ternarylogic_epi64(a0,a2,s68,0x96);
    x1=_mm512_ternarylogic_epi64(a1,a2,s78,0x96);
    x2=_mm512_ternarylogic_epi64(a3,a5,s68,0x96);
    x3=_mm512_ternarylogic_epi64(a4,a5,s78,0x96);
}
// Exact inverse of packEight: eight 128-bit coordinates back to blocks.
static SPIN_FORCEINLINE void unpackPair(__m512i lo,__m512i hi,Block* output) {
    const auto basis=_mm512_set1_epi64(0x8040201008040201ULL);
    const auto a=_mm512_gf2p8affine_epi64_epi8(basis,lo,0);
    const auto b=_mm512_gf2p8affine_epi64_epi8(basis,hi,0);
    _mm512_store_si512(output,_mm512_permutex2var_epi8(a,unpackIndex<0>(),b));
    _mm512_store_si512(output+4,_mm512_permutex2var_epi8(a,unpackIndex<4>(),b));
}
static SPIN_FORCEINLINE void mixColumn(__m512i* v,Block* output,const __m512i* m) {
    flat9Adjoint(v[0],v[2],v[4],v[6],m);
    flat9Adjoint(v[1],v[3],v[5],v[7],m);
    unpackPair(v[0],v[1],output);unpackPair(v[2],v[3],output+8);
    unpackPair(v[4],v[5],output+16);unpackPair(v[6],v[7],output+24);
}
// Keep every eighth pair in cache, starting from packet 2. With the
// eight-column schedule, also cache the last pair in column 1.
// Use the same compile-time selection for stores and write prefetches.
static constexpr bool cachePair(unsigned index) {
#if defined(__clang__)
    return index%16==2;
#else
    return index%16==2 || index==14;
#endif
}
template<unsigned Column, unsigned J>
static SPIN_FORCEINLINE void storeStriped(const __m512i* v,std::byte* base,
                                         const std::uint32_t* dst) {
    constexpr auto index=8*Column+J;
    const auto basis=_mm512_set1_epi64(0x8040201008040201ULL);
    const auto a=_mm512_gf2p8affine_epi64_epi8(basis,v[J],0);
    const auto b=_mm512_gf2p8affine_epi64_epi8(basis,v[J+1],0);
    auto* lo=reinterpret_cast<__m512i*>(base+dst[index]);
    auto* hi=reinterpret_cast<__m512i*>(base+dst[index+1]);
    const auto x=_mm512_permutex2var_epi8(a,unpackIndex<0>(),b);
    const auto y=_mm512_permutex2var_epi8(a,unpackIndex<4>(),b);
    if constexpr(cachePair(index)) {
        _mm512_store_si512(lo,x);
        _mm512_store_si512(hi,y);
    } else {
        _mm512_stream_si512(lo,x);
        _mm512_stream_si512(hi,y);
    }
}

template<unsigned Column>
static SPIN_FORCEINLINE void stripedColumn(__m512i* v,Block* output,
    const std::uint64_t* coeff,const std::uint32_t* dst) {
#if defined(__GNUC__) && !defined(__clang__)
    const auto* m=coeff;
#else
    __m512i m[9];
    for(unsigned i=0;i<9;++i) m[i]=_mm512_set1_epi64(std::int64_t(coeff[i]));
#endif
    flat9Adjoint(v[0],v[2],v[4],v[6],m);
    flat9Adjoint(v[1],v[3],v[5],v[7],m);
    auto* base=reinterpret_cast<std::byte*>(output);
    storeStriped<Column,0>(v,base,dst);
    storeStriped<Column,2>(v,base,dst);
    storeStriped<Column,4>(v,base,dst);
    storeStriped<Column,6>(v,base,dst);
}

// Encodes record lanes First..First+C-1 of one group. Wider records may be
// split into passes so the packed state, input and output stay L1-resident.
template<unsigned L,unsigned First,unsigned C,bool Scatter=false,bool Striped=false,unsigned... Lane>
static SPIN_NOINLINE void groupForward(const Block* __restrict input,Block* __restrict output,
    std::size_t plane,const std::array<std::uint64_t,9>* __restrict coeff,
    std::integer_sequence<unsigned,Lane...> lanes,const std::uint32_t* dst=nullptr) {
    Packed<C> packed;
    if constexpr(Striped) {
        static_assert(Scatter && L==1 && First==0 && C==1);
        // Each pair of planes has all four systematic symbols ready.
        // Form its parity while the inputs are still live.
        auto* v=packed.v[0];
        auto prepare=[&]<unsigned P>() {
            packLanes<0,P,L,First,C>(input,packed,lanes);
            packLanes<1,P,L,First,C>(input,packed,lanes);
            packLanes<2,P,L,First,C>(input,packed,lanes);
            packLanes<3,P,L,First,C>(input,packed,lanes);
            parityForward<P>(v);
            parityForward<P+1>(v);
        };
        prepare.template operator()<0>();prepare.template operator()<2>();
        prepare.template operator()<4>();prepare.template operator()<6>();
        // All destinations are distinct. Clang schedules four columns at
        // a time, while GCC benefits from alternating parity and systematic
        // columns in reverse order. Neither order changes the destination map.
#if defined(__clang__)
        for(unsigned c=0;c<8;c+=4) {
            [&]<unsigned... I>(std::integer_sequence<unsigned,I...>) {
                (stripedColumn<I>(v+8*(c+I),output,coeff[c+I].data(),dst+c*8),...);
            }(std::integer_sequence<unsigned,0,1,2,3>{});
        }
#else
        [&]<unsigned... I>(std::integer_sequence<unsigned,I...>) {
            (stripedColumn<I>(v+8*I,output,coeff[I].data(),dst),...);
        }(std::integer_sequence<unsigned,7,3,6,2,5,1,4,0>{});
#endif
        return;
    }
#define SPIN_RS8_PACK(S,P) packLanes<S,P,L,First,C>(input,packed,lanes)
    SPIN_RS8_PACK(0,0);SPIN_RS8_PACK(1,0);SPIN_RS8_PACK(2,0);SPIN_RS8_PACK(3,0);
    SPIN_RS8_PACK(0,2);SPIN_RS8_PACK(1,2);SPIN_RS8_PACK(2,2);SPIN_RS8_PACK(3,2);
    SPIN_RS8_PACK(0,4);SPIN_RS8_PACK(1,4);SPIN_RS8_PACK(2,4);SPIN_RS8_PACK(3,4);
    SPIN_RS8_PACK(0,6);SPIN_RS8_PACK(1,6);SPIN_RS8_PACK(2,6);SPIN_RS8_PACK(3,6);
#undef SPIN_RS8_PACK
    (parityPlanes(packed.v[Lane]),...);
    for(unsigned column=0;column<8;++column) {
        __m512i m[9];
        for(unsigned i=0;i<9;++i) m[i]=_mm512_set1_epi64(std::int64_t(coeff[column][i]));
        if constexpr(Scatter) {
            static_assert(L==1 && First==0 && C==1);
            auto* v=packed.v[0]+8*column;
            flat9Adjoint(v[0],v[2],v[4],v[6],m);
            flat9Adjoint(v[1],v[3],v[5],v[7],m);
            auto* base=reinterpret_cast<std::byte*>(output);
            const auto basis=_mm512_set1_epi64(0x8040201008040201ULL);
            for(unsigned j=0;j<8;j+=2) {
                const auto a=_mm512_gf2p8affine_epi64_epi8(basis,v[j],0);
                const auto b=_mm512_gf2p8affine_epi64_epi8(basis,v[j+1],0);
                const auto* pair=dst+8*column+j;
                _mm512_stream_si512(reinterpret_cast<__m512i*>(base+pair[0]),
                                    _mm512_permutex2var_epi8(a,unpackIndex<0>(),b));
                _mm512_stream_si512(reinterpret_cast<__m512i*>(base+pair[1]),
                                    _mm512_permutex2var_epi8(a,unpackIndex<4>(),b));
            }
        } else {
            (mixColumn(packed.v[Lane]+8*column,output+(First+Lane)*plane+32*column,m),...);
        }
    }
}
#ifndef SPIN_RS8_OUTER_SPLIT2
#define SPIN_RS8_OUTER_SPLIT2 0
#endif
#ifndef SPIN_RS8_OUTER_SPLIT
#define SPIN_RS8_OUTER_SPLIT 1
#endif
template<unsigned L>
static void outer(const Block* input,Block* scratch,const Plan& plan) {
    const auto plane=plan.scratchBlocks();
    for(std::size_t group=0;group<plan.groups;++group) {
        const auto* in=input+128*L*group;auto* out=scratch+groupStride*group;
        const auto* coeff=plan.adjoint.data()+8*group;
        if constexpr(L==2 && SPIN_RS8_OUTER_SPLIT2) {
            groupForward<2,0,1>(in,out,plane,coeff,std::make_integer_sequence<unsigned,1>{});
            groupForward<2,1,1>(in,out,plane,coeff,std::make_integer_sequence<unsigned,1>{});
        } else if constexpr(L==4 && SPIN_RS8_OUTER_SPLIT) {
            groupForward<4,0,2>(in,out,plane,coeff,std::make_integer_sequence<unsigned,2>{});
            groupForward<4,2,2>(in,out,plane,coeff,std::make_integer_sequence<unsigned,2>{});
        } else {
            groupForward<L,0,L>(in,out,plane,coeff,std::make_integer_sequence<unsigned,L>{});
        }
    }
}
// The prefetches track the cached pairs in storeStriped. Each packet
// occupies its own cache line and each destination is written once.
#if defined(SPIN_GENERATED_OUTER)
extern "C" {
using ScatterKernel = void(const Block*, Block*, const std::array<std::uint64_t,9>*,
                           const std::uint32_t*, std::size_t);
ScatterKernel spin_scatter_cached, spin_scatter_asm, spin_scatter_sparse, spin_scatter_stream;
#if defined(SPIN_GENERATED_INNER)
void spin_inner_stream(const Block*,const std::uint64_t*,std::size_t,Block*);
#endif
}
#endif
static SPIN_NOINLINE void scatterStriped(const Block* __restrict input,Block* __restrict output,
                                        const Plan& plan,[[maybe_unused]] bool fresh=false,
                                        [[maybe_unused]] bool reused=false) {
#if defined(SPIN_GENERATED_OUTER)
    // Reduce the fraction of cached output pairs as the working set grows.
    const auto* matrices=plan.adjoint.data();
    const auto* route=plan.scatterBytes.data();
    // Avoid fetching most destination lines just to overwrite them when
    // the caller expects a cold buffer. Keep the all-streaming large path.
    if(!fresh && plan.k<=262144)
        spin_scatter_cached(input,output,matrices,route,plan.groups);
    else if(!fresh && plan.k<=1572864)
        spin_scatter_asm(input,output,matrices,route,plan.groups);
    else if(plan.k<=3145728)
        spin_scatter_sparse(input,output,matrices,route,plan.groups);
    else if(!fresh && reused && plan.k<=4194304) {
        // Cache 8 MiB of scattered packets across the first 2^21 inputs.
        // Both route slices use absolute offsets from the same output base.
        constexpr std::size_t head=(1u<<21)/128;
        spin_scatter_sparse(input,output,matrices,route,head);
        spin_scatter_stream(input+128*head,output,matrices+8*head,route+64*head,plan.groups-head);
    } else
        spin_scatter_stream(input,output,matrices,route,plan.groups);
#else
    const auto* offsets=plan.scatterBytes.data();
    constexpr std::size_t ahead=4;
    for(std::size_t g=0;g<plan.groups;++g) {
        if(g+ahead<plan.groups) {
            const auto* in=reinterpret_cast<const char*>(input+128*(g+ahead));
            const auto* coeff=reinterpret_cast<const char*>(plan.adjoint.data()+8*(g+ahead));
            const auto* route=reinterpret_cast<const char*>(offsets+64*(g+ahead));
            for(unsigned i=0;i<32;++i) _mm_prefetch(in+64*i,_MM_HINT_T1);
            for(unsigned i=0;i<9;++i) _mm_prefetch(coeff+64*i,_MM_HINT_T1);
            for(unsigned i=0;i<4;++i) _mm_prefetch(route+64*i,_MM_HINT_T1);
        }
        if(g+2<plan.groups) {
            const auto* next=offsets+64*(g+2);
            const auto* base=reinterpret_cast<const std::byte*>(output);
            auto prefetchPair=[&]<unsigned I>() {
                if constexpr(cachePair(I)) {
                    SPIN_PREFETCH(base+next[I],1);
                    SPIN_PREFETCH(base+next[I+1],1);
                }
            };
            [&]<unsigned... I>(std::integer_sequence<unsigned,I...>) {
                (prefetchPair.template operator()<2*I>(),...);
            }(std::make_integer_sequence<unsigned,32>{});
        }
        groupForward<1,0,1,true,true>(input+128*g,output,0,plan.adjoint.data()+8*g,
            std::make_integer_sequence<unsigned,1>{},offsets+64*g);
    }
#endif
}

}

void outerForwardFast(const Block* input,Block* scratch,const Plan& plan,unsigned lanes) {
    if(lanes==1) outer<1>(input,scratch,plan);
    else if(lanes==2) outer<2>(input,scratch,plan);
    else outer<4>(input,scratch,plan);
}
void forwardFast(const Block* input,Block* output,Block* scratch,const Plan& plan,
                 unsigned lanes,bool stream,[[maybe_unused]] bool fresh,[[maybe_unused]] bool reused) {
    // Disjoint 128-bit buffers only.
    if(lanes==1 && stream && !plan.scatterBytes.empty() && input!=output
       && !(reinterpret_cast<std::uintptr_t>(output)&63U)) {
#if defined(SPIN_GENERATED_OUTER)
#if defined(SPIN_GENERATED_INNER)
        // Cold matrix planes: route into the workspace and stream the
        // evaluated packets straight to their final, contiguous addresses.
        // The cached scatter needs no fence before the inner reads it.
        if(fresh && plan.k<=262144 && plan.certified22Plan->directForward) {
            spin_scatter_cached(input,scratch,plan.adjoint.data(),plan.scatterBytes.data(),plan.groups);
            spin_inner_stream(scratch,plan.certified22Plan->forwardUpdates.data(),plan.n/64,output);
            _mm_sfence();
            return;
        }
#endif
        scatterStriped(input,output,plan,fresh,reused);
#else
        if(plan.groups<=8192) {
            scatterStriped(input,output,plan);
        } else {
            for(std::size_t g=0;g<plan.groups;++g)
                groupForward<1,0,1,true>(input+128*g,output,0,plan.adjoint.data()+8*g,
                    std::make_integer_sequence<unsigned,1>{},plan.scatterBytes.data()+64*g);
        }
#endif
        _mm_sfence();
        certified22::forwardRoutedInplace(output,*plan.certified22Plan);
        return;
    }
    outerForwardFast(input,scratch,plan,lanes);
    certified22::forwardInnerFast(scratch,output,*plan.certified22Plan,lanes,stream,plan.scratchBlocks());
}
}
