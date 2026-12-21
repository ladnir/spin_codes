// Included by the AVX2+GFNI translation unit. Four adjacent pairs of
// 128-bit records become four vectors of independent 8-bit field elements.
// Each YMM half holds eight columns. The only cross-half traffic is at the
// pair/column boundary. Keep the VEX register set sufficient throughout.
struct Quad { V v[4]; };
static SPIN_FORCEINLINE V pairTranspose(V q) {
    // Reverse both axes. This makes the qword bit transpose self-inverse.
    return affine(_mm256_set1_epi64x(0x0102040810204080LL),q);
}

static SPIN_FORCEINLINE Quad packPairs(V a,V b,V c,V d) {
    const auto dc0=_mm256_unpacklo_epi8(d,c),dc1=_mm256_unpackhi_epi8(d,c);
    const auto ba0=_mm256_unpacklo_epi8(b,a),ba1=_mm256_unpackhi_epi8(b,a);
    const auto x0=_mm256_unpacklo_epi16(dc0,ba0),x1=_mm256_unpackhi_epi16(dc0,ba0);
    const auto x2=_mm256_unpacklo_epi16(dc1,ba1),x3=_mm256_unpackhi_epi16(dc1,ba1);
    const auto odd0=_mm256_permute2x128_si256(x0,x2,0x31),even0=_mm256_permute2x128_si256(x0,x2,0x20);
    const auto odd1=_mm256_permute2x128_si256(x1,x3,0x31),even1=_mm256_permute2x128_si256(x1,x3,0x20);
    return {{pairTranspose(_mm256_unpacklo_epi8(odd0,even0)),pairTranspose(_mm256_unpackhi_epi8(odd0,even0)),
             pairTranspose(_mm256_unpacklo_epi8(odd1,even1)),pairTranspose(_mm256_unpackhi_epi8(odd1,even1))}};
}

static SPIN_FORCEINLINE Quad unpackPairs(V a,V b,V c,V d) {
    // Interleave the two columns in each half in record order.
    const auto mask=_mm256_setr_epi8(7,15,6,14,5,13,4,12,3,11,2,10,1,9,0,8,
                                     7,15,6,14,5,13,4,12,3,11,2,10,1,9,0,8);
    a=_mm256_shuffle_epi8(pairTranspose(a),mask);
    b=_mm256_shuffle_epi8(pairTranspose(b),mask);
    c=_mm256_shuffle_epi8(pairTranspose(c),mask);
    d=_mm256_shuffle_epi8(pairTranspose(d),mask);
    const auto ab0=_mm256_unpacklo_epi16(a,b),ab1=_mm256_unpackhi_epi16(a,b);
    const auto cd0=_mm256_unpacklo_epi16(c,d),cd1=_mm256_unpackhi_epi16(c,d);
    return {{_mm256_permute4x64_epi64(_mm256_unpacklo_epi32(ab0,cd0),0xd8),
             _mm256_permute4x64_epi64(_mm256_unpackhi_epi32(ab0,cd0),0xd8),
             _mm256_permute4x64_epi64(_mm256_unpacklo_epi32(ab1,cd1),0xd8),
             _mm256_permute4x64_epi64(_mm256_unpackhi_epi32(ab1,cd1),0xd8)}};
}

#if defined(SPIN_GFNI_ASM)
extern "C" {
using PairKernel = void(const Block*,Block*,std::size_t,const std::uint64_t*,const std::uint32_t*);
PairKernel spin_pair_inplace,spin_pair_reverse,spin_pair_reverse_cached,spin_pair_gather,spin_pair_gather_cached;
}

template<bool Reverse,bool Stream,bool Inplace=false>
static SPIN_FORCEINLINE void pairInner(const Block* input,Block* output,const certified22::Plan& plan) {
    const auto epochs=plan.n/64;
    if constexpr(Reverse) {
        const auto last=epochs-1;
        auto* kernel=Stream?spin_pair_reverse:spin_pair_reverse_cached;
        kernel(input+64*last,output,epochs,plan.updates.data()+9*last,plan.routeBytes.data()+16*last);
    } else {
        auto* kernel=Inplace?spin_pair_inplace:Stream?spin_pair_gather:spin_pair_gather_cached;
        kernel(input,output,epochs,plan.forwardUpdates.data(),plan.routeBytes.data());
    }
}
#else
// Zen 4 favors sequential input prefetches even for cached reverse stores.
// Select at build time so the epoch has no CPU check or extra branch.
#if defined(SPIN_GFNI_ZEN4)
constexpr bool pairZen4=true;
#else
constexpr bool pairZen4=false;
#endif

template<bool Reverse,bool Stream,bool Inplace=false>
struct PairIO {
    const std::byte* src;
    std::byte* dst;
    const std::uint32_t* route;
    const std::byte* ahead;
    const std::uint32_t* aheadRoute;

    template<unsigned Packet> SPIN_FORCEINLINE void prefetch() const {
        // Cached reverse stores visit scattered lines. Bring those lines
        // in before writing them and leave sequential reads to the CPU.
        if constexpr(Reverse && !Stream && !pairZen4)
            _mm_prefetch(reinterpret_cast<const char*>(dst+aheadRoute[Packet]),_MM_HINT_T0);
        else if constexpr(Reverse || Inplace)
            _mm_prefetch(reinterpret_cast<const char*>(ahead+64*Packet),_MM_HINT_T0);
        else
            _mm_prefetch(reinterpret_cast<const char*>(src+aheadRoute[Packet]),_MM_HINT_T0);
    }

    template<unsigned I> SPIN_FORCEINLINE V read() const {
        if constexpr(Reverse || Inplace)
            return _mm256_loadu_si256(reinterpret_cast<const V*>(src+32*I));
        else
            return _mm256_load_si256(reinterpret_cast<const V*>(src+route[I/2]+32*(I%2)));
    }
    template<unsigned Packet> SPIN_FORCEINLINE void write(V low,V high) const {
        auto* p=dst;
        if constexpr(Reverse) p+=route[Packet];
        else p+=64*Packet;
        if constexpr(Stream) {
            _mm256_stream_si256(reinterpret_cast<V*>(p),low);
            _mm256_stream_si256(reinterpret_cast<V*>(p+32),high);
        } else {
            _mm256_storeu_si256(reinterpret_cast<V*>(p),low);
            _mm256_storeu_si256(reinterpret_cast<V*>(p+32),high);
        }
    }
};

template<class IO>
static SPIN_FORCEINLINE void pairEpoch(const IO& io,V* SPIN_RESTRICT state,const std::uint64_t* row) {
#include "SpinPairEpoch.inc"
}

template<bool Reverse,bool Stream,bool Inplace=false>
#if defined(__GNUC__) && !defined(__clang__) && defined(__OPTIMIZE__)
// Keep the generated XOR trees and short live ranges. GCC's second
// scheduling pass also clusters the 16 prefetches at the loop head.
__attribute__((optimize("no-tree-ter","no-schedule-insns2","no-tree-reassoc")))
#endif
static SPIN_NOINLINE void pairInner(const Block* input,Block* output,
                                   const certified22::Plan& plan) {
    alignas(64) V state[12]{};
    const auto epochs=plan.n/64;
    const auto* rows=Reverse?plan.updates.data():plan.forwardUpdates.data();
    const auto* src=reinterpret_cast<const std::byte*>(input);
    auto* dst=reinterpret_cast<std::byte*>(output);
    for(std::size_t i=0;i<epochs;++i) {
        const auto e=Reverse?epochs-1-i:i;
        const auto* r=plan.routeBytes.data()+16*e;
        constexpr unsigned distance=Reverse && !Stream && !pairZen4 ? 1 :
                                    Reverse && Stream && pairZen4 ? 8 : 10;
        const auto ahead=i+distance<epochs?(Reverse?e-distance:e+distance):e;
        const PairIO<Reverse,Stream,Inplace> io{
            src+(Reverse||Inplace?1024*e:0),dst+(Reverse?0:1024*e),r,
            src+1024*ahead,plan.routeBytes.data()+16*ahead};
        pairEpoch(io,state,rows+9*e);
    }
    if constexpr(Stream) _mm_sfence();
}

#endif

struct alignas(64) PairPlanes { V v[8][4][4]; };
// One group at a time: each YMM contains two consecutive records. The
// group uses four chunks per plane and has no odd-group cleanup.
static SPIN_FORCEINLINE V loadPair(const Block* p) {
    return _mm256_loadu_si256(reinterpret_cast<const V*>(p));
}
template<bool Stream> static SPIN_FORCEINLINE void storePair(Block* p,V v) {
    if constexpr(Stream) _mm256_stream_si256(reinterpret_cast<V*>(p),v);
    else _mm256_storeu_si256(reinterpret_cast<V*>(p),v);
}

template<bool Stream>
static SPIN_NOINLINE void pairTransposeOuter(const Block* __restrict scratch,Block* __restrict output,
                                              const Plan& plan) {
    for(std::size_t g=0;g<plan.groups;++g) {
        PairPlanes p;
        const auto* in=scratch+groupStride*g;
        const auto* field=plan.field.data()+8*g;
        for(unsigned s=0;s<8;++s) {
            // Read the streamed scratch sequentially, six symbols ahead.
            // The lookahead crosses into the next group, including padding.
            if constexpr(Stream) {
                if(g+1<plan.groups) {
                    const auto* pre=reinterpret_cast<const char*>(in+32*(s+6));
                    for(unsigned j=0;j<8;++j) _mm_prefetch(pre+64*j,_MM_HINT_T0);
                }
            }
            Quad n[4];
            for(unsigned i=0;i<4;++i) {
                const auto* a=in+32*s+8*i;
                n[i]=packPairs(loadPair(a),loadPair(a+2),loadPair(a+4),loadPair(a+6));
            }
            ByteMul t[9];
            for(unsigned j=0;j<9;++j) t[j]={_mm256_set1_epi8(char(field[s][j]))};
            for(unsigned m=0;m<4;++m)
                flat9(n[0].v[m],n[1].v[m],n[2].v[m],n[3].v[m],t,
                      p.v[s][0][m],p.v[s][1][m],p.v[s][2][m],p.v[s][3][m]);
        }
        transposeParity<4>(p);
        for(unsigned q=0;q<4;++q)
            for(unsigned i=0;i<4;++i) {
                const auto* x=p.v[q][i];
                const auto b=unpackPairs(x[0],x[1],x[2],x[3]);
                for(unsigned j=0;j<4;++j) storePair<Stream>(output+128*g+messageBlock(q,i,2*j),b.v[j]);
            }
    }
    if constexpr(Stream) _mm_sfence();
}

template<bool Scatter>
static SPIN_NOINLINE void pairForwardOuter(const Block* __restrict message,Block* __restrict output,
                                           const Plan& plan) {
    for(std::size_t g=0;g<plan.groups;++g) {
        PairPlanes p;
        for(unsigned q=0;q<4;++q)
            for(unsigned i=0;i<4;++i) {
                const auto* a=message+128*g+messageBlock(q,i,0);
                const auto b=packPairs(loadPair(a),loadPair(a+2),loadPair(a+16),loadPair(a+18));
                for(unsigned j=0;j<4;++j) p.v[q][i][j]=b.v[j];
            }
        forwardParity<4>(p);
        for(unsigned s=0;s<8;++s) {
            // Spread the next 2 KiB of requests across the eight symbols.
            // A burst of 32 requests competes with the streaming scatter.
            if constexpr(Scatter) {
                if(g+2<plan.groups) {
                    const auto* pre=reinterpret_cast<const char*>(message+128*(g+2));
                    for(unsigned j=0;j<4;++j) _mm_prefetch(pre+64*(4*s+j),_MM_HINT_T0);
                }
            }
            Table t[9];
            for(unsigned j=0;j<9;++j) t[j]=table(plan.adjoint[8*g+s][j]);
            for(unsigned m=0;m<4;++m)
                flat9Adjoint(p.v[s][0][m],p.v[s][1][m],p.v[s][2][m],p.v[s][3][m],t);
            for(unsigned i=0;i<4;++i) {
                const auto* x=p.v[s][i];
                const auto b=unpackPairs(x[0],x[1],x[2],x[3]);
                for(unsigned j=0;j<2;++j) {
                    Block* dst;
                    if constexpr(Scatter)
                        dst=output+plan.scatterBytes[64*g+8*s+2*i+j]/16;
                    else
                        dst=output+groupStride*g+32*s+8*i+4*j;
                    storePair<Scatter>(dst,b.v[2*j]);
                    storePair<Scatter>(dst+2,b.v[2*j+1]);
                }
            }
        }
    }
    if constexpr(Scatter) _mm_sfence();
}
