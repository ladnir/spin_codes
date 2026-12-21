#include <spin/Code.h>
#include <spin/PreparedEncoder.h>
#include "../src/Cpu.h"
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <new>
#include <span>
#include <utility>
#include <vector>
#ifdef _MSC_VER
#include <malloc.h>
#endif

// Count both ordinary and aligned allocations across the public hot path.
static std::atomic<std::size_t> allocations=0;
void* operator new(std::size_t n) {++allocations;if(auto* p=std::malloc(n?n:1))return p;throw std::bad_alloc();}
void* operator new[](std::size_t n) {return ::operator new(n);}
void operator delete(void* p) noexcept {std::free(p);}
void operator delete[](void* p) noexcept {std::free(p);}
void operator delete(void* p,std::size_t) noexcept {std::free(p);}
void operator delete[](void* p,std::size_t) noexcept {std::free(p);}
void* operator new(std::size_t n,std::align_val_t a) {
    ++allocations;
#ifdef _MSC_VER
    auto* p=_aligned_malloc(n?n:1,std::size_t(a));
#else
    void* p=nullptr;if(posix_memalign(&p,std::size_t(a),n?n:1))p=nullptr;
#endif
    if(p)return p;throw std::bad_alloc();
}
void* operator new[](std::size_t n,std::align_val_t a) {return ::operator new(n,a);}
void operator delete(void* p,std::align_val_t) noexcept {
#ifdef _MSC_VER
    _aligned_free(p);
#else
    std::free(p);
#endif
}
void operator delete[](void* p,std::align_val_t a) noexcept {::operator delete(p,a);}
void operator delete(void* p,std::size_t,std::align_val_t a) noexcept {::operator delete(p,a);}
void operator delete[](void* p,std::size_t,std::align_val_t a) noexcept {::operator delete(p,a);}

namespace {
constexpr auto family=spin::Parameters::PacketRs8T64;
static_assert(static_cast<std::uint32_t>(family)==8);
struct Block {std::uint64_t words[2]{};bool operator==(const Block&) const=default;};
// Backend under test against the Reference oracle: Automatic, or Avx2 or
// Avx2Gfni, Portable or Neon when run as "spin_rs8_test avx2", "gfni",
// "portable" or "neon".
spin::Backend tested=spin::Backend::Automatic;
constexpr bool aarch64=SPIN_AARCH64; // NEON kernel built (not SPIN_PORTABLE)
struct Context {const char* test="metadata";std::size_t k=0;std::uint64_t route=0,inner=0;unsigned width=16,offset=0;} context;
void require(bool value,const char* message) {
    if(value)return;
    std::cerr<<"rs8 context: "<<context.test<<" K="<<context.k<<" seeds="<<context.route<<','<<context.inner
        <<" width="<<8*context.width<<" offset="<<context.offset<<'\n';
    throw std::runtime_error(message);
}
template<class F> void rejects(F f) {
    bool rejected=false;try{f();}catch(const std::invalid_argument&){rejected=true;}
    require(rejected,"invalid operation accepted");
}
template<class F> void noAlloc(F f) {
    const auto before=allocations.load();f();require(allocations.load()==before,"encoding/rebind allocated");
}
bool equal(std::span<const std::byte> a,std::span<const std::byte> b) {
    return a.size()==b.size() && !std::memcmp(a.data(),b.data(),a.size());
}
void compare(std::span<const std::byte> a,std::span<const std::byte> b,const char* message) {
    if(equal(a,b))return;
    std::size_t first=0;while(first<std::min(a.size(),b.size()) && a[first]==b[first])++first;
    std::cerr<<"first mismatching byte="<<first<<" record="<<first/context.width<<'\n';require(false,message);
}
void fill(std::span<std::byte> bytes,std::uint64_t seed) {
    require(bytes.size()%8==0,"partial fill word");
    for(std::size_t i=0;i<bytes.size();i+=8) {
        seed+=0x9e3779b97f4a7c15ULL;auto z=seed;
        z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;z^=z>>31;
        std::memcpy(bytes.data()+i,&z,8);
    }
}
std::uint64_t checksum(std::span<const std::byte> bytes) {
    std::uint64_t result=0;
    for(std::size_t i=0;i<bytes.size();i+=8) {
        std::uint64_t word;std::memcpy(&word,bytes.data()+i,8);
        result=(result^word)*0x100000001b3ULL;
    }
    return result;
}
void knownAnswer(std::size_t k,std::uint64_t route,std::uint64_t inner,
                 std::span<const std::byte> forward,std::span<const std::byte> transpose) {
    // Captured only after agreement with the independent frozen RS8 oracle.
    // K <= 65536 entries re-captured after RS8 switched to the s22 inner at every
    // size (2026-11-11); larger sizes are unchanged.
    // Keep seeded-map stability checked even when research tests are disabled.
    struct Answer {std::size_t k;std::uint64_t route,inner,forward,transpose;};
    constexpr Answer answers[]{
        {2176,17,43,0x481a133e50d1b0feULL,0x11a3b5ade0d8e9e1ULL},
        {65536,17,43,0x5fe61e43675ff13aULL,0x1cde7011f1c84d6fULL},
        {65664,17,43,0x15e592e1cd42252eULL,0xcb7f7e09d69af5baULL},
        {262144,17,43,0x6ba2298f22327d90ULL,0xcca5522d981204ffULL},
        {1048576,41,41,0xcec49afc83e022aeULL,0x0d05d97a7217c697ULL}};
    for(const auto& answer:answers)if(k==answer.k && route==answer.route && inner==answer.inner) {
        require(checksum(forward)==answer.forward,"seeded forward map changed");
        require(checksum(transpose)==answer.transpose,"seeded transpose map changed");
    }
}
void guards(std::span<const std::byte> storage,std::size_t offset,std::size_t bytes) {
    const auto marker=[](auto b){return b==std::byte{0xa5};};
    require(std::all_of(storage.begin(),storage.begin()+offset,marker),"prefix guard changed");
    require(std::all_of(storage.begin()+offset+bytes,storage.end(),marker),"suffix guard changed");
}
Block dot(std::span<const std::byte> a,std::span<const std::byte> b) {
    require(a.size()==b.size() && a.size()%16==0,"adjoint shape");Block result;
    for(std::size_t i=0;i<a.size();i+=16) {
        Block x,y;std::memcpy(&x,a.data()+i,16);std::memcpy(&y,b.data()+i,16);
        result.words[0]^=x.words[0]&y.words[0];result.words[1]^=x.words[1]&y.words[1];
    }
    return result;
}
void metadata() {
    require(spin::message_alignment(family)==128,"natural size alignment");
    constexpr std::size_t maximum=(std::numeric_limits<std::uint32_t>::max()/(260ULL*16))*128;
    for(auto k:{std::size_t{128},std::size_t{256},std::size_t{384},std::size_t{2048},std::size_t{65536},
                std::size_t{262144},std::size_t{1048576},maximum})
        noAlloc([&]{require(spin::valid_message_size(family,k),"natural size rejected");});
    for(auto k:{std::size_t{0},std::size_t{1},std::size_t{127},std::size_t{129},maximum+128,
                std::numeric_limits<std::size_t>::max()}) {
        noAlloc([&]{require(!spin::valid_message_size(family,k),"invalid/overflow size accepted");});
        rejects([&]{spin::Code code({k,family,17,43});});
    }
    spin::Code code({384,family,17,43}),scalar(code.specification(),{spin::Backend::Reference});
    require(code.message_size()==384 && code.code_size()==768 && code.setup_bytes()>0,"shape/setup size");
    require(code.descriptor()==scalar.descriptor(),"backend changes map descriptor");
    spin::Code tiled(code.specification(),{spin::Backend::Reference,8});
    require(code.descriptor()==tiled.descriptor(),"fixed tile changes descriptor");
    for(unsigned tile:{1U,4U,16U})rejects([&]{spin::Code bad(code.specification(),{spin::Backend::Reference,tile});});
    const auto descriptor=code.descriptor();require(descriptor[8]==std::byte{8},"descriptor family ID");
    for(unsigned i=0;i<8;++i) {
        require(descriptor[16+i]==std::byte((384ULL>>(8*i))&255),"descriptor K");
        require(descriptor[24+i]==std::byte((17ULL>>(8*i))&255),"descriptor route seed");
        require(descriptor[32+i]==std::byte((43ULL>>(8*i))&255),"descriptor inner seed");
    }
    require(code.backend()==(spin::capabilities().avx512?spin::Backend::Avx512:
        spin::detail::cpu_avx2gfni()?spin::Backend::Avx2Gfni:spin::capabilities().avx2?spin::Backend::Avx2:
        aarch64?spin::Backend::Neon:spin::Backend::Portable),"automatic backend");
    for(auto width:{spin::Width::Bits128,spin::Width::Bits256,spin::Width::Bits512})
        require(code.supports_forward(width) && scalar.supports_forward(width),"forward width unsupported");
    require(code.supports_transpose() && !code.supports_transpose(spin::Width::Bits256) &&
        !code.supports_transpose(spin::Width::Bits512),"transpose capabilities");
    rejects([&]{code.make_workspace(static_cast<spin::Width>(17));});
    // Identifiers 1-7 named retired families; they are never accepted.
    for(std::uint32_t retired=0;retired<8;++retired) {
        const auto p=static_cast<spin::Parameters>(retired);
        require(!spin::valid_message_size(p,16384),"retired family accepted");
        rejects([&]{spin::Code wrong({16384,p,17,43});});
        rejects([&]{spin::PreparedEncoder wrong({16384,p,17,43});});
        rejects([&]{(void)spin::message_alignment(p);});
    }
    require(spin::CodeSpec{384}.parameters==family,"default family");
    const auto caps=spin::capabilities();
    require(caps.avx2==spin::detail::cpu_avx2() && caps.avx2gfni==spin::detail::cpu_avx2gfni() &&
            caps.avx512==spin::detail::cpu_packet512(),"capabilities");
    if(!spin::capabilities().avx2) {
        bool failed=false;try{spin::Code forced({384,family,17,43},{spin::Backend::Avx2});}
        catch(const std::runtime_error&){failed=true;}require(failed,"unavailable AVX2 accepted");
    }
    if(!spin::capabilities().avx512) {
        bool failed=false;try{spin::Code forced({384,family,17,43},{spin::Backend::Avx512});}
        catch(const std::runtime_error&){failed=true;}require(failed,"unavailable ISA accepted");
    }
}
#if defined(SPIN_GENERATED_OUTER) || defined(SPIN_GENERATED_GFNI)
// Compare all four generated store policies against the scalar map. In
// particular this catches bad GFNI memory displacements in older assemblers.
void generatedScatterCase(std::size_t k,spin::Backend backend=spin::Backend::Automatic) {
    spin::Code code({k,family,17,43},{backend});
    if(backend==spin::Backend::Automatic && code.backend()!=spin::Backend::Avx512)return;
    context={"generated scatter",k,17,43};
    spin::Buffer input(k*16),expected(k*32),output(k*32);
    fill(input.bytes(),1949);
    {
        spin::Code scalar(code.specification(),{spin::Backend::Reference});
        auto work=scalar.make_workspace();
        scalar.forward_bytes(input.bytes(),expected.bytes(),work);
    }
    auto work=code.make_workspace();
    // Repeat on the same destination to exercise the split scatter at large K.
    for(auto stores:{spin::OutputStores::Streaming,spin::OutputStores::Streaming,spin::OutputStores::Fresh,spin::OutputStores::Cached}) {
        std::fill(output.bytes().begin(),output.bytes().end(),std::byte{0xa5});
        noAlloc([&]{code.forward_bytes(input.bytes(),output.bytes(),work,stores);});
        compare(output.bytes(),expected.bytes(),"generated forward mismatch");
    }
}
#endif

void transposeCase(std::size_t k,std::uint64_t route,std::uint64_t inner) {
    const auto n=2*k;spin::Code code({k,family,route,inner},{tested}),scalar(code.specification(),{spin::Backend::Reference});
    context={"transpose/adjoint",k,route,inner};auto work=code.make_workspace(),sw=scalar.make_workspace();
    spin::Buffer source(n*16),input(n*16+128),output(k*16+128),expected(k*16),message(k*16),encoded(n*16);
    fill(source.bytes(),913);fill(message.bytes(),1949);
    noAlloc([&]{scalar.transpose_bytes(source.bytes(),expected.bytes(),sw);});
    for(unsigned offset:{0U,16U,32U,48U}) {
        context.offset=offset;std::fill(input.bytes().begin(),input.bytes().end(),std::byte{0xa5});
        std::fill(output.bytes().begin(),output.bytes().end(),std::byte{0xa5});
        auto in=input.bytes().subspan(64+offset,n*16),out=output.bytes().subspan(64+offset,k*16);
        std::memcpy(in.data(),source.bytes().data(),in.size());
        noAlloc([&]{code.transpose_bytes(in,out,work);});compare(out,expected.bytes(),"scalar/automatic transpose mismatch");
        compare(in,source.bytes(),"transpose modified input");guards(input.bytes(),64+offset,n*16);guards(output.bytes(),64+offset,k*16);
#if defined(SPIN_GENERATED_OUTER)
        // Select the streaming outer kernel independently of input alignment.
        if((k==196736 || k==262272 || k==1572864) && offset) {
            std::fill(output.bytes().begin(),output.bytes().end(),std::byte{0xa5});
            auto aligned=output.bytes().subspan(64,k*16);
            noAlloc([&]{code.transpose_bytes(in,aligned,work);});
            compare(aligned,expected.bytes(),"unaligned source, aligned transpose output");
            guards(output.bytes(),64,k*16);
            compare(in,source.bytes(),"aligned transpose output modified input");
        }
#endif
        noAlloc([&]{code.transpose_inplace_bytes(in,work);});compare(in.first(k*16),expected.bytes(),"in-place prefix mismatch");
        compare(in.subspan(k*16),source.bytes().subspan(k*16),"in-place suffix changed");guards(input.bytes(),64+offset,n*16);
        // Exercise every alignment at the cached and streaming boundaries.
        if(k>65536 && k!=196608 && k!=196736 && k!=262272 &&
           k!=1048704 && k!=1572864 && k!=1572992 && k!=2097280)break;
    }
    noAlloc([&]{code.forward_bytes(message.bytes(),encoded.bytes(),work);});
    knownAnswer(k,route,inner,encoded.bytes(),expected.bytes());
    require(dot(encoded.bytes(),source.bytes())==dot(message.bytes(),expected.bytes()),"128 independent bitwise adjoints fail");
    noAlloc([&]{code.transpose_bytes(source.bytes(),output.bytes().first(k*16),work);});
    compare(output.bytes().first(k*16),expected.bytes(),"forward/transpose dirty-workspace reuse");
    if(k>2048)return;
    rejects([&]{code.transpose_bytes(source.bytes(),source.bytes().first(k*16),work);});
    rejects([&]{code.transpose_bytes(source.bytes(),source.bytes().subspan(16,k*16),work);});
    rejects([&]{code.transpose_bytes(input.bytes().subspan(1,n*16),expected.bytes(),work);});
    rejects([&]{code.transpose_bytes(source.bytes(),output.bytes().subspan(1,k*16),work);});
    rejects([&]{code.transpose_inplace_bytes(input.bytes().subspan(1,n*16),work);});
    rejects([&]{code.transpose_inplace_bytes(source.bytes().first(n*16-1),work);});
    auto wide=code.make_workspace(spin::Width::Bits256);
    rejects([&]{code.transpose_bytes(source.bytes(),expected.bytes(),wide);});
    rejects([&]{code.transpose_inplace_bytes(source.bytes(),wide);});
    for(auto coordinate:{std::size_t{0},std::size_t{63},std::size_t{64},n/2,n-65,n-1}) {
        std::fill(source.bytes().begin(),source.bytes().end(),std::byte{});
        source.bytes()[16*coordinate]=std::byte{1};source.bytes()[16*coordinate+15]=std::byte{128};
        noAlloc([&]{scalar.transpose_bytes(source.bytes(),expected.bytes(),sw);code.transpose_bytes(source.bytes(),output.bytes().first(k*16),work);});
        compare(output.bytes().first(k*16),expected.bytes(),"sparse physical-boundary mismatch");
    }
}
void forwardWidths(std::size_t k,spin::Width width) {
    const std::size_t n=2*k;const auto bytes=static_cast<unsigned>(width);
    spin::Code code({k,family,17,43},{tested}),scalar(code.specification(),{spin::Backend::Reference});
    context={"forward widths",k,17,43,bytes};auto work=code.make_workspace(width),sw=scalar.make_workspace(width),narrow=code.make_workspace();
    spin::Buffer input(k*bytes+128),original(k*bytes),output(n*bytes+128),expected(n*bytes),plane(k*16),encoded(n*16);
    auto in=input.bytes().subspan(16,k*bytes);
    for(unsigned pattern=0;pattern<3;++pattern) {
        fill(in,1949);if(pattern)std::fill(in.begin(),in.end(),std::byte{});
        if(pattern==2){in.front()=std::byte{1};in.back()=std::byte{128};}
        std::memcpy(original.bytes().data(),in.data(),in.size());
        noAlloc([&]{scalar.forward_bytes(in,expected.bytes(),sw);});
        if(pattern==1)require(std::all_of(expected.bytes().begin(),expected.bytes().end(),[](auto b){return b==std::byte{};}),"nonzero image of zero");
        for(unsigned offset:{0U,16U,32U,48U})for(auto stores:{spin::OutputStores::Streaming,spin::OutputStores::Cached,spin::OutputStores::Fresh}) {
            context.offset=offset;std::fill(output.bytes().begin(),output.bytes().end(),std::byte{0xa5});
            auto out=output.bytes().subspan(64+offset,n*bytes);
            noAlloc([&]{code.forward_bytes(in,out,work,stores);});compare(out,expected.bytes(),"forward fallback mismatch");
            compare(in,original.bytes(),"forward modified input");guards(output.bytes(),64+offset,n*bytes);
        }
        if(pattern==0)for(unsigned lane=0;lane<bytes/16;++lane) {
            for(std::size_t i=0;i<k;++i)std::memcpy(plane.bytes().data()+16*i,in.data()+bytes*i+16*lane,16);
            noAlloc([&]{code.forward_bytes(plane.bytes(),encoded.bytes(),narrow);});
            for(std::size_t i=0;i<n;++i)require(!std::memcmp(expected.bytes().data()+bytes*i+16*lane,encoded.bytes().data()+16*i,16),"wide lane differs from narrow map");
        }
    }
    rejects([&]{code.forward_bytes(in.first(in.size()-1),expected.bytes(),work);});
    rejects([&]{code.forward_bytes(in,expected.bytes().first(n*bytes-1),work);});
    rejects([&]{code.forward_bytes(input.bytes().subspan(1,k*bytes),expected.bytes(),work);});
    rejects([&]{code.forward_bytes(in,output.bytes().subspan(1,n*bytes),work);});
    rejects([&]{code.forward_bytes(output.bytes().first(k*bytes),output.bytes().first(n*bytes),work);});
}
void ownershipAndSeeds() {
    constexpr std::size_t k=384,n=2*k;context={"ownership/seeds",k,17,43};
    spin::Code base({k,family,17,43});auto work=base.make_workspace();
    spin::Buffer input(n*16),reference(k*16),actual(k*16),expected(k*16);fill(input.bytes(),913);
    base.transpose_bytes(input.bytes(),reference.bytes(),work);
    spin::Code same(base.specification());rejects([&]{same.transpose_bytes(input.bytes(),actual.bytes(),work);});
    for(auto seeds:std::array<std::pair<std::uint64_t,std::uint64_t>,2>{{{18,43},{17,44}}}) {
        spin::Code changed({k,family,seeds.first,seeds.second});auto fresh=changed.make_workspace();
        changed.transpose_bytes(input.bytes(),expected.bytes(),fresh);
        require(base.descriptor()!=changed.descriptor() && !equal(reference.bytes(),expected.bytes()),"seed has no effect");
        noAlloc([&]{changed.prepare_workspace(work);changed.transpose_bytes(input.bytes(),actual.bytes(),work);});
        compare(actual.bytes(),expected.bytes(),"rebind retained stale setup");
        rejects([&]{base.transpose_bytes(input.bytes(),actual.bytes(),work);});
        auto moved=std::move(changed);auto retained=moved;auto movedWork=std::move(work);
        rejects([&]{changed.transpose_bytes(input.bytes(),actual.bytes(),movedWork);});
        rejects([&]{moved.transpose_bytes(input.bytes(),actual.bytes(),work);});
        noAlloc([&]{retained.transpose_bytes(input.bytes(),actual.bytes(),movedWork);});
        compare(actual.bytes(),expected.bytes(),"move/share invalidates workspace");work=std::move(movedWork);
    }
    // Rebinding across sizes may allocate, but must discard the old geometry.
    spin::Code large({2048,family,17,43}),small({1920,family,17,43});
    auto otherSize=large.make_workspace();spin::Buffer smallInput(3840*16),smallOutput(1920*16),smallExpected(1920*16);
    fill(smallInput.bytes(),913);
    rejects([&]{small.transpose_bytes(smallInput.bytes(),smallOutput.bytes(),otherSize);});
    auto own=small.make_workspace();small.transpose_bytes(smallInput.bytes(),smallExpected.bytes(),own);
    small.prepare_workspace(otherSize);
    noAlloc([&]{small.transpose_bytes(smallInput.bytes(),smallOutput.bytes(),otherSize);});
    compare(smallOutput.bytes(),smallExpected.bytes(),"cross-size rebind map mismatch");
}
void preparedFull() {
    constexpr std::size_t k=384,n=2*k;
    for(auto backend:{spin::Backend::Reference,spin::Backend::Portable,tested}) {
        context={"prepared Full",k,17,43};spin::PreparedEncoder prepared({k,family,17,43},{spin::SetupMode::Full},{backend});
        rejects([&]{prepared.setBankedScratchPolicy(spin::BankedScratchPolicy::Streaming);});
        auto work=prepared.make_workspace();const auto bytes=work.bytes();
        require(prepared.supports_transpose(),"prepared capabilities");
        rejects([&]{prepared.make_workspace(spin::Width::Bits256);});
        spin::Buffer input(n*16),actual(k*16),expected(k*16),previous(k*16),inplace(n*16);fill(input.bytes(),913);
        bool havePrevious=false;
        for(auto seed:{spin::CodeSeed{17,43},spin::CodeSeed{18,43},spin::CodeSeed{18,44}}) {
            prepared.setCodeSeed(seed);noAlloc([&]{prepared.setCodeSeed(seed);});
            spin::Code fresh({k,family,seed.route,seed.inner},{spin::Backend::Reference});auto fw=fresh.make_workspace();
            fresh.transpose_bytes(input.bytes(),expected.bytes(),fw);
            noAlloc([&]{prepared.transpose_bytes(input.bytes(),actual.bytes(),work);});
            compare(actual.bytes(),expected.bytes(),"prepared refreshed map mismatch");require(work.bytes()==bytes,"refresh resized scratch");
            if(havePrevious)require(!equal(actual.bytes(),previous.bytes()),"refresh did not change map");
            std::memcpy(previous.bytes().data(),actual.bytes().data(),actual.bytes().size());havePrevious=true;
            std::memcpy(inplace.bytes().data(),input.bytes().data(),input.bytes().size());
            noAlloc([&]{prepared.transpose_inplace_bytes(inplace.bytes(),work);});
            compare(inplace.bytes().first(k*16),expected.bytes(),"prepared in-place prefix");
            compare(inplace.bytes().subspan(k*16),input.bytes().subspan(k*16),"prepared in-place suffix");
            const auto descriptor=prepared.descriptor();
            require(descriptor[4]==std::byte{2} && descriptor[8]==std::byte{8} && descriptor[12]==std::byte{},"prepared descriptor");
            for(unsigned i=0;i<8;++i) {
                require(descriptor[24+i]==std::byte((seed.route>>(8*i))&255),"prepared route descriptor");
                require(descriptor[32+i]==std::byte((seed.inner>>(8*i))&255),"prepared inner descriptor");
            }
        }
        prepared.setCodeSeed({91,17});spin::Code fresh({k,family,91,17},{spin::Backend::Reference});auto fw=fresh.make_workspace();
        fresh.transpose_bytes(input.bytes(),expected.bytes(),fw);
        noAlloc([&]{prepared.prepare_workspace(work);prepared.transpose_bytes(input.bytes(),actual.bytes(),work);});
        compare(actual.bytes(),expected.bytes(),"explicit prepared rebind");
        spin::PreparedEncoder other({k,family,91,17},{spin::SetupMode::Full},{backend});auto wrong=other.make_workspace();
        rejects([&]{prepared.prepare_workspace(wrong);});rejects([&]{prepared.transpose_bytes(input.bytes(),actual.bytes(),wrong);});
        auto moved=std::move(prepared);auto movedWork=std::move(work);
        require(!prepared.supports_transpose() && prepared.descriptor()==std::array<std::byte,56>{},"moved-from metadata");
        rejects([&]{prepared.setCodeSeed({17,43});});rejects([&]{prepared.transpose_bytes(input.bytes(),actual.bytes(),movedWork);});
        rejects([&]{moved.prepare_workspace(work);});
        noAlloc([&]{moved.prepare_workspace(movedWork);moved.transpose_bytes(input.bytes(),actual.bytes(),movedWork);});
        compare(actual.bytes(),expected.bytes(),"prepared move lost setup");
    }
}
}
// Banked Turbo is heuristic, so there is no independent oracle for its map.
// Check that the AVX-512 live tables and the Portable (scalar) live tables
// describe the same code after every refresh, that refresh is deterministic,
// allocation-free and seed-sensitive, and that it differs from Full setup.
void preparedBanked(std::size_t k) {
    const auto n=2*k;context={"prepared banked",k,17,43};
    require(!spin::PreparedEncoder::supports_full_stream(k+1),"unaligned full stream");
    if(tested==spin::Backend::Automatic)
        require(spin::PreparedEncoder::supports_full_stream(k)==
                spin::PreparedEncoder({k,family,17,43}).supports_reverse_stream(),"stream query mismatch");
    const spin::SetupOptions banked{spin::SetupMode::BankedHeuristic,0x1234567};
    spin::PreparedEncoder portable({k,family,17,43},banked,{spin::Backend::Reference});
    spin::PreparedEncoder automatic({k,family,17,43},banked,{tested});
    using Policy=spin::BankedScratchPolicy;
    rejects([&]{automatic.setBankedScratchPolicy(static_cast<Policy>(77));});
    require(automatic.supports_transpose(),"banked capabilities");
    rejects([&]{automatic.make_workspace(spin::Width::Bits256);});
    auto pw=portable.make_workspace(),aw=automatic.make_workspace();const auto bytes=aw.bytes();
    require(!portable.supports_reverse_stream(),"unexpected reference feed");
    rejects([&]{portable.reverse_stream(pw);});
#if defined(SPIN_GENERATED_INNER) && defined(SPIN_GENERATED_OUTER)
    if(k>=524288 && k<=2097152 && automatic.backend()==spin::Backend::Avx512)
        require(automatic.supports_reverse_stream(),"missing reverse feed");
#endif
    spin::Buffer input(n*16),actual(k*16),expected(k*16),first(k*16),inplace(n*16),full(k*16);fill(input.bytes(),913);
    const std::array<spin::CodeSeed,4> seeds{{{17,43},{18,43},{18,44},{17,43}}};
    for(unsigned i=0;i<seeds.size();++i) {
        const auto seed=seeds[i];
        noAlloc([&]{automatic.setCodeSeed(seed);});portable.setCodeSeed(seed);
        portable.transpose_bytes(input.bytes(),expected.bytes(),pw);
        const auto before=automatic.descriptor();
        noAlloc([&]{automatic.setBankedScratchPolicy(Policy::Automatic);});
        noAlloc([&]{automatic.transpose_bytes(input.bytes(),actual.bytes(),aw);});
        compare(actual.bytes(),expected.bytes(),"banked fast/scalar live tables disagree");
        require(aw.bytes()==bytes,"banked refresh resized scratch");
        if(i==0) std::memcpy(first.bytes().data(),actual.bytes().data(),k*16);
        else if(i==3) compare(actual.bytes(),first.bytes(),"banked refresh not deterministic");
        else require(!equal(actual.bytes(),first.bytes()),"banked seed has no effect");
        std::memcpy(inplace.bytes().data(),input.bytes().data(),n*16);
        noAlloc([&]{automatic.setBankedScratchPolicy(Policy::Streaming);});
        require(before==automatic.descriptor(),"scratch hint changed descriptor");
        noAlloc([&]{automatic.transpose_inplace_bytes(inplace.bytes(),aw);});
        compare(inplace.bytes().first(k*16),expected.bytes(),"banked in-place prefix");
        compare(inplace.bytes().subspan(k*16),input.bytes().subspan(k*16),"banked in-place suffix");
        if(automatic.supports_reverse_stream()) {
            std::vector<Block> reversed(n),tile(128*31);
            for(std::size_t j=0;j<n;j+=64)
                std::memcpy(reversed.data()+j,input.bytes().data()+(n-j-64)*16,1024);
            if(i%2) automatic.setBankedScratchPolicy(Policy::Automatic);
            const std::span<const Block> src(reversed);
            const std::span<Block> dst(tile);
            auto collect=[&](std::size_t off,std::span<const Block> part) {
                std::memcpy(full.bytes().data()+16*off,part.data(),part.size_bytes());
            };
            if(!i) {
                auto feed=automatic.reverse_stream(aw);
                rejects([&]{automatic.reverse_stream(aw);});
                feed.push(src.first(1));
                rejects([&]{feed.push(src);});
                bool incomplete=false;
                try {feed.finish(dst,collect);}catch(const std::logic_error&){incomplete=true;}
                require(incomplete,"incomplete stream accepted");
            }
            noAlloc([&]{
                auto feed=automatic.reverse_stream(aw);
                for(std::size_t j=0;j<n;) {
                    const auto count=std::min(n-j,std::size_t(j==0?1:6720+2*i));
                    feed.push(src.subspan(j,count));
                    j+=count;
                }
                feed.finish(dst,collect);
            });
            compare(full.bytes(),expected.bytes(),"reverse stream vs reference");
        }
        const auto d=automatic.descriptor();
        require(d[8]==std::byte{8} && d[12]==std::byte{1} && d[40]==std::byte{0x67} && d[48]==std::byte{1},"banked descriptor");
    }
    spin::Code exact({k,family,17,43});auto ew=exact.make_workspace();
    exact.transpose_bytes(input.bytes(),full.bytes(),ew);
    require(!equal(full.bytes(),first.bytes()),"banked aliases Full setup");
    if(automatic.supports_reverse_stream()) {
        spin::PreparedEncoder regular({k,family,17,43},{},{tested});
        require(regular.supports_reverse_stream(),"missing full stream");
        auto work=regular.make_workspace();
        std::vector<Block> tile(128*31),reversed(n);
        for(std::size_t j=0;j<n;j+=64)
            std::memcpy(reversed.data()+j,input.bytes().data()+(n-j-64)*16,1024);
        for(auto seed : {spin::CodeSeed{17,43},spin::CodeSeed{19,45}}) {
            regular.setCodeSeed(seed);
            noAlloc([&] {
                auto feed=regular.reverse_stream(work);
                const std::span<const Block> src(reversed);
                for(std::size_t j=0;j<n;j+=65539)
                    feed.push(src.subspan(j,std::min<std::size_t>(65539,n-j)));
                feed.finish(std::span<Block>(tile),[&](std::size_t off,std::span<const Block> part) {
                    std::memcpy(actual.bytes().data()+16*off,part.data(),part.size_bytes());
                });
            });
            regular.transpose_bytes(input.bytes(),expected.bytes(),work);
            compare(actual.bytes(),expected.bytes(),"full stream vs ordinary transpose");
        }
    }
    spin::PreparedEncoder otherBank({k,family,17,43},{spin::SetupMode::BankedHeuristic,0x7654321});
    auto ow=otherBank.make_workspace();otherBank.transpose_bytes(input.bytes(),actual.bytes(),ow);
    require(!equal(actual.bytes(),first.bytes()),"bank seed has no effect");
    rejects([&]{automatic.transpose_bytes(input.bytes(),actual.bytes(),ow);});
}
int main(int argc,char** argv) {try {
    if(argc>1 && !std::strcmp(argv[1],"avx2")) {
        if(!spin::capabilities().avx2){std::cout<<"rs8 AVX2 SKIP: no AVX2\n";return 77;}
        tested=spin::Backend::Avx2;
    } else if(argc>1 && !std::strcmp(argv[1],"portable")) {
        tested=spin::Backend::Portable;
    } else if(argc>1 && !std::strcmp(argv[1],"gfni")) {
        if(!spin::detail::cpu_avx2gfni()){std::cout<<"rs8 AVX2+GFNI SKIP: unavailable\n";return 77;}
        tested=spin::Backend::Avx2Gfni;
    } else if(argc>1 && !std::strcmp(argv[1],"neon")) {
        if(!aarch64){std::cout<<"rs8 NEON SKIP: not AArch64\n";return 77;}
        tested=spin::Backend::Neon;
    }
    metadata();
    for(auto k:{std::size_t{128},std::size_t{256},std::size_t{384},std::size_t{1920},std::size_t{2048},
                std::size_t{2176},std::size_t{6144},std::size_t{65408},std::size_t{65536},std::size_t{65664},std::size_t{262016},std::size_t{262144},
                std::size_t{262272}})transposeCase(k,17,43);
    transposeCase(1048576,41,41);
#if defined(SPIN_GENERATED_GFNI)
    if(tested==spin::Backend::Avx2Gfni)
        for(auto k:{128U,16384U,16512U,262144U,262272U,1048704U}) generatedScatterCase(k,tested);
#endif
#if defined(SPIN_GENERATED_INNER)
    if(tested==spin::Backend::Automatic)
        for(auto k:{524288U,524416U,786432U,786560U,1048704U,1310720U,1310848U,2097152U,2097280U})transposeCase(k,17,43);
#endif
#if defined(SPIN_GENERATED_OUTER)
    if(tested==spin::Backend::Automatic) {
        for(auto k:{196608U,196736U,1572864U,1572992U}) transposeCase(k,17,43);
        // Fresh uses separate routed scratch and output through K=2^18.
        for(auto k:{128U,65536U,262144U,262272U,1572992U,3145856U}) generatedScatterCase(k);
    }
#endif
    transposeCase(2048,1,1);transposeCase(2048,913,1123);
    for(auto k:{std::size_t{128},std::size_t{384},std::size_t{65536},std::size_t{65664}})
        for(auto width:{spin::Width::Bits128,spin::Width::Bits256,spin::Width::Bits512})forwardWidths(k,width);
    ownershipAndSeeds();preparedFull();
    for(auto k:{std::size_t{128},std::size_t{384},std::size_t{65536},std::size_t{65664}})preparedBanked(k);
#if defined(SPIN_GENERATED_INNER)
    if(tested==spin::Backend::Automatic && spin::capabilities().avx512)
        for(auto k:{524288U,1048576U,1048704U,2097152U})preparedBanked(k);
#endif
    std::cout<<(tested==spin::Backend::Avx2?"rs8 AVX2 ":tested==spin::Backend::Portable?"rs8 portable ":tested==spin::Backend::Neon?"rs8 NEON ":tested==spin::Backend::Avx2Gfni?"rs8 AVX2+GFNI ":"rs8 ")<<"API PASS: natural sizing, scalar/automatic transpose, wide forward lanes, bitwise adjoints, guards, seeds, ownership, refresh, allocation-free encoding\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
