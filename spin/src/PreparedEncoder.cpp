#include <spin/PreparedEncoder.h>
#include "kernels/SetupRandom.h"
#include "kernels/WorkspaceRouting.h"
#include "Cpu.h"
#include "MemoryPolicy.h"
#include "Turbo.h"
#include <cstring>
#include <algorithm>
#include <limits>
#include <mutex>
#include <numeric>
#include <optional>

namespace spin::detail {
// Banked Turbo (PacketRs8T64) is heuristic. Full setup is certified under an
// ideal-randomness assumption on the seed expander; banked setup instead
// samples a structurally different, correlated distribution (one bank reused
// across codes) that the analysis does not cover. The bank is an exact Turbo
// plan drawn from the bank seed. A code seed selects
//  - route: a uniform order of the 64 bank regions and a rotation of each
//    region's group destinations;
//  - inner: a uniform order of the bank's GL22 epoch updates;
//  - outer: fresh nonzero GF(2^32) scalars, exactly the Full-mode outer.
// Refresh writes the live plan in place: no allocation, O(K) copying. The
// tables are kept in step only for the kernels that read them (see oracle,
// scalars); every kernel reads routeBytes and updates.
struct TurboBank {
    rs8::Plan bank,live;
    Backend kernel;
    // oracle: the Reference kernel reads route and reverseMatrices; scalars:
    // the Reference and Portable kernels read the outer scalars.
    bool oracle,scalars;
    BankedScratchPolicy scratchPolicy = BankedScratchPolicy::Automatic;
    std::array<std::uint32_t,64> regions{};
    std::array<std::uint32_t,64> shifts{};
    std::vector<std::uint32_t> epochs;
    TurboBank(CodeSpec s,std::uint64_t bankSeed,Backend k)
        :bank(s.message_size,bankSeed,bankSeed^0x7475726b62616e6bULL,turboSetupPath(k)),
         live(s.message_size,bankSeed,bankSeed^0x7475726b62616e6bULL,turboSetupPath(k)),kernel(k),oracle(k==Backend::Reference),scalars(k==Backend::Reference || k==Backend::Portable),
         epochs(s.message_size/32) {
        refresh(s.route_seed,s.inner_seed);
    }
    static std::uint32_t below(kernel::setup::Words& words,std::uint64_t n) noexcept {
        return std::uint32_t(kernel::setup::mulhi(words(),n));
    }
    void updateStores() noexcept {
#if defined(SPIN_GENERATED_INNER)
        auto& plan=*live.certified22Plan;
        if(kernel!=Backend::Avx512 || plan.k<524288 || plan.k>2097152)
            return;
        plan.bankedStores=true;
        plan.cachedRegions=0;
        // At 40 MiB of input and up, the Zen 4 sweep favored streaming.
        if(scratchPolicy==BankedScratchPolicy::Streaming || plan.k>=1310720) return;
        // A source region routes K/2 bytes. Retain up to 18 MiB across
        // refreshes. Only a boundary epoch can straddle two regions.
        const auto keep=(18u*1024*1024*2)/plan.k;
        for(unsigned j=0;j<64;++j)
            plan.cachedRegions |= std::uint64_t(regions[j]<keep)<<j;
#endif
    }
    void refresh(std::uint64_t routeSeed,std::uint64_t innerSeed) noexcept {
        using kernel::setup::Words;
        const auto& b=*bank.certified22Plan;
        auto& l=*live.certified22Plan;
        const auto groups=b.groups;
        Words routeWords(routeSeed^0x62616e6b726f7574ULL);
        std::iota(regions.begin(),regions.end(),0U);
        for(unsigned n=64;n>1;--n) std::swap(regions[n-1],regions[below(routeWords,n)]);
        updateStores();
        for(auto& shift:shifts) shift=below(routeWords,groups);
        const auto copyRoute=[&](const std::vector<std::uint32_t>& from,std::vector<std::uint32_t>& to) {
            for(unsigned region=0;region<64;++region) {
                const auto* source=from.data()+regions[region]*groups;
                auto* target=to.data()+region*groups;
                const auto shift=shifts[region];
                std::memcpy(target+shift,source,(groups-shift)*sizeof(std::uint32_t));
                std::memcpy(target,source+groups-shift,shift*sizeof(std::uint32_t));
            }
        };
        copyRoute(b.routeBytes,l.routeBytes);
        if(oracle) copyRoute(b.route,l.route);
        Words innerWords(innerSeed^0x62616e6b696e6e72ULL);
        std::iota(epochs.begin(),epochs.end(),0U);
        for(auto n=epochs.size();n>1;--n) std::swap(epochs[n-1],epochs[below(innerWords,n)]);
        // The gather reads the bank in shuffled order; once the bank has left
        // the cache (large K, after the caller's own data passes) each 72-byte
        // record is a dependent miss. Prefetch a few records ahead. A hint
        // only: the copied values are unchanged.
        constexpr std::size_t ahead=16;
        for(std::size_t e=0;e<epochs.size();++e) {
#if defined(__GNUC__) || defined(__clang__)
            if(e+ahead<epochs.size()) {
                const auto* next=b.updates.data()+9*epochs[e+ahead];
                __builtin_prefetch(next);__builtin_prefetch(next+8);
            }
#endif
            std::memcpy(l.updates.data()+9*e,b.updates.data()+9*epochs[e],9*sizeof(std::uint64_t));
            if(oracle) l.reverseMatrices[e]=b.reverseMatrices[epochs[e]];
        }
        rs8::refreshOuterTranspose(live,routeSeed,scalars);
        // Bit tables follow the live routes, updates and field (refresh is exclusive).
        if(bitsBuilt) bits.build(live,turboBitsFast(kernel));
    }
    // Built on the first bit workspace, then kept current by refresh.
    const rs8::bits::Tables& bitTables() {
        std::lock_guard<std::mutex> lock(bitMutex);
        if(!bitsBuilt) { bits.build(live,turboBitsFast(kernel)); bitsBuilt=true; }
        return bits;
    }
    rs8::bits::Tables bits;
    bool bitsBuilt=false;
    std::mutex bitMutex;
    std::size_t bytes() const noexcept {
        return bank.setupBytes()+live.setupBytes()+epochs.capacity()*sizeof(epochs[0])+bits.bytes();
    }
};
static bool fullStreamSupported(std::size_t k,Backend backend) noexcept {
#if defined(SPIN_GENERATED_INNER) && defined(SPIN_GENERATED_OUTER)
    return backend==Backend::Avx512 && k>=524288 && k<=2097152 &&
           valid_message_size(Parameters::PacketRs8T64,k);
#else
    (void)k;(void)backend;
    return false;
#endif
}
struct PreparedState {
    std::uint64_t revision=0;
    CodeSpec spec;
    SetupOptions setup;
    ExecutionOptions execution;
    std::optional<Code> full;
    std::optional<TurboBank> turbo;
    bool canStream() const noexcept {
#if defined(SPIN_GENERATED_INNER) && defined(SPIN_GENERATED_OUTER)
        if(turbo) return turbo->live.certified22Plan->bankedStores;
        return fullStreamSupported(spec.message_size,full->backend());
#else
        return false;
#endif
    }
    PreparedState(CodeSpec s,SetupOptions o,ExecutionOptions e):spec(s),setup(o),execution(e) {
        if(!valid_message_size(s.parameters,s.message_size))throw std::invalid_argument("SPIN invalid prepared geometry");
        if(o.mode==SetupMode::Full)full.emplace(s,e);
        else if(o.mode==SetupMode::BankedHeuristic) {
            if(e.tile_rows && e.tile_rows!=8)
                throw std::invalid_argument("SPIN Turbo tile geometry is fixed (8 rows)");
            turbo.emplace(s,o.bank_seed,selectTurboBackend(e.backend));
        } else throw std::invalid_argument("SPIN unknown setup mode");
    }
};
constexpr std::size_t carryBytes=6*64,streamBytes=carryBytes+1024;
struct PreparedScratch {
    bool streaming=false;
    std::shared_ptr<PreparedState> owner;
    Width width;
    std::optional<spin::Workspace> full;
    // Banked owns the route buffer here. Full borrows it from the bound
    // workspace and needs only the aligned carry and partial epoch.
    std::optional<Buffer> turbo;
    StreamAccess streamAccess() {
        if(full) return StreamAccess::from(*full);
        return {owner->turbo->live,turbo->bytes().data()};
    }
    std::byte* carry() {
        auto bytes=turbo->bytes();
        return bytes.data()+bytes.size()-streamBytes;
    }
    PreparedScratch(std::shared_ptr<PreparedState> s,Width w,MemoryPolicy policy)
        :owner(std::move(s)),width(w) {
        (void)resolveMemoryPolicy(0,policy);
        if(owner->full) {
            full.emplace(owner->full->make_workspace(w,policy));
            if(owner->canStream()) turbo.emplace(streamBytes,MemoryPolicy::Normal);
        }
        else {
            const auto& plan=owner->turbo->live;
            const auto extra=plan.certified22Plan->bankedStores?streamBytes:0;
            turbo.emplace(plan.scratchBlocks()*sizeof(storage::block)+extra,policy);
            if(resolveMemoryPolicy(turbo->bytes().size(),policy)==MemoryPolicy::Normal)
                kernel::workspace_routing::adviseOwned(turbo->bytes().data(),turbo->allocation_bytes());
        }
    }
};
struct PreparedBitScratch {
    std::shared_ptr<PreparedState> owner;
    std::optional<spin::BitWorkspace> full;
    std::optional<rs8::bits::Scratch> turbo;
    explicit PreparedBitScratch(std::shared_ptr<PreparedState> s):owner(std::move(s)) {
        if(owner->full)full.emplace(owner->full->make_bit_workspace());
        else { (void)owner->turbo->bitTables(); turbo.emplace(owner->turbo->live); }
    }
};
static const PreparedState& checkedPreparedState(const std::shared_ptr<PreparedState>& state) {
    if(!state) throw std::invalid_argument("SPIN moved-from prepared encoder");
    return *state;
}
}
namespace spin {
PreparedEncoder::PreparedEncoder(CodeSpec s,SetupOptions o,ExecutionOptions e)
    :state_(std::make_shared<detail::PreparedState>(s,o,e)) {}
PreparedEncoder::~PreparedEncoder()=default;
PreparedEncoder::PreparedEncoder(PreparedEncoder&&) noexcept=default;
PreparedEncoder& PreparedEncoder::operator=(PreparedEncoder&&) noexcept=default;
void PreparedEncoder::setBankedScratchPolicy(BankedScratchPolicy policy) {
    detail::checkedPreparedState(state_);
    if(!state_->turbo)
        throw std::invalid_argument("SPIN banked scratch policy requires BankedHeuristic setup");
    if(policy!=BankedScratchPolicy::Automatic && policy!=BankedScratchPolicy::Streaming)
        throw std::invalid_argument("SPIN invalid banked scratch policy");
    state_->turbo->scratchPolicy=policy;
    ++state_->revision;
    state_->turbo->updateStores();
}
void PreparedEncoder::setCodeSeed(CodeSeed seed) {
    detail::checkedPreparedState(state_);
    if(seed==CodeSeed{state_->spec.route_seed,state_->spec.inner_seed})return;
    if(state_->turbo)state_->turbo->refresh(seed.route,seed.inner);
    else {
        auto spec=state_->spec;spec.route_seed=seed.route;spec.inner_seed=seed.inner;
        // Build before committing, preserving the old encoder on allocation failure.
        state_->full=Code(spec,state_->execution);
    }
    state_->spec.route_seed=seed.route;state_->spec.inner_seed=seed.inner;
    ++state_->revision;
}
CodeSpec PreparedEncoder::specification() const noexcept{return state_?state_->spec:CodeSpec{0};}
SetupOptions PreparedEncoder::setup_options() const noexcept{return state_?state_->setup:SetupOptions{};}
std::size_t PreparedEncoder::message_size() const noexcept{return state_?state_->spec.message_size:0;}
std::size_t PreparedEncoder::code_size() const noexcept{return 2*message_size();}
std::size_t PreparedEncoder::setup_bytes() const noexcept {
    if(!state_)return 0;
    return state_->turbo?state_->turbo->bytes():state_->full->setup_bytes();
}
Backend PreparedEncoder::backend() const noexcept {
    if(!state_)return Backend::Automatic;
    return state_->full?state_->full->backend():state_->turbo->kernel;
}
bool PreparedEncoder::supports_transpose(Width width) const noexcept {
    if(!state_)return false;
    return state_->full?state_->full->supports_transpose(width):width==Width::Bits128;
}
std::array<std::byte,56> PreparedEncoder::descriptor() const noexcept {
    std::array<std::byte,56> out{};
    if(!state_)return out;
    out[0]=std::byte{'S'};out[1]=std::byte{'P'};out[2]=std::byte{'I'};out[3]=std::byte{'N'};
    auto put=[&](unsigned pos,std::uint64_t x,unsigned n){for(unsigned i=0;i<n;++i)out[pos+i]=std::byte((x>>(8*i))&255);};
    put(4,2,4);put(8,std::uint32_t(state_->spec.parameters),4);put(12,std::uint32_t(state_->setup.mode),4);
    put(16,message_size(),8);put(24,state_->spec.route_seed,8);put(32,state_->spec.inner_seed,8);
    if(state_->turbo){put(40,state_->setup.bank_seed,8);put(48,1,8);}
    return out;
}
PreparedEncoder::Workspace::Workspace(std::shared_ptr<detail::PreparedState> s,Width width,MemoryPolicy policy)
    :scratch_(std::make_unique<detail::PreparedScratch>(std::move(s),width,policy)) {}
PreparedEncoder::Workspace::~Workspace()=default;
PreparedEncoder::Workspace::Workspace(Workspace&&) noexcept=default;
PreparedEncoder::Workspace& PreparedEncoder::Workspace::operator=(Workspace&&) noexcept=default;
std::size_t PreparedEncoder::Workspace::bytes() const noexcept {
    if(!scratch_)return 0;
    return (scratch_->turbo?scratch_->turbo->allocation_bytes():0)+
           (scratch_->full?scratch_->full->bytes():0);
}
Width PreparedEncoder::Workspace::width() const noexcept {
    return scratch_?scratch_->width:Width::Bits128;
}
PreparedEncoder::Workspace PreparedEncoder::make_workspace(Width width,MemoryPolicy policy) const {
    detail::checkedPreparedState(state_);
    if(!supports_transpose(width))
        throw std::invalid_argument("SPIN prepared transpose does not support this record width");
    return Workspace(state_,width,policy);
}
Buffer PreparedEncoder::make_buffer(Width width,MemoryPolicy policy) const {
    detail::checkedPreparedState(state_);
    if(!supports_transpose(width))
        throw std::invalid_argument("SPIN prepared transpose does not support this record width");
    if(state_->full)return state_->full->make_buffer(width,policy);
    const auto element=static_cast<unsigned>(width);
    if(code_size()>std::numeric_limits<std::size_t>::max()/element)
        throw std::length_error("SPIN prepared buffer size overflow");
    return Buffer(code_size()*element,policy);
}
void PreparedEncoder::prepare_workspace(Workspace& w) const {
    detail::checkedPreparedState(state_);
    if(!w.scratch_ || w.scratch_->streaming || w.scratch_->owner!=state_ || w.scratch_->width!=Width::Bits128)
        throw std::invalid_argument("SPIN prepared workspace mismatch");
    if(state_->full)state_->full->prepare_workspace(*w.scratch_->full);
}
#if defined(SPIN_GENERATED_INNER) && defined(SPIN_GENERATED_OUTER)
namespace {
using Record=detail::storage::block;
extern "C" {
using FeedKernel=void(const Record*,const std::uint64_t*,std::size_t,Record*,
                      const std::uint32_t*,unsigned char*);
FeedKernel spin_reverse_feedcached,spin_reverse_feedstream;
void spin_transpose_outer_tile(const Record*,Record*,const std::array<std::uint8_t,9>*,std::size_t);
}
}
#endif

bool PreparedEncoder::supports_full_stream(std::size_t k) noexcept {
    return detail::fullStreamSupported(k,detail::selectTurboBackend(Backend::Automatic));
}
bool PreparedEncoder::supports_reverse_stream() const noexcept {
    return state_ && state_->canStream();
}
PreparedEncoder::ReverseStream PreparedEncoder::reverse_stream(Workspace& w) const {
    if(!supports_reverse_stream()) throw std::invalid_argument("SPIN reverse stream unavailable");
    prepare_workspace(w);
    return ReverseStream(*w.scratch_);
}
PreparedEncoder::ReverseStream::ReverseStream(detail::PreparedScratch& s)
    :scratch_(&s),left_(s.owner->spec.message_size/32),revision_(s.owner->revision) {
    s.streaming=true;
    std::memset(s.carry(),0,detail::carryBytes);
}
PreparedEncoder::ReverseStream::~ReverseStream() { scratch_->streaming=false; }

void PreparedEncoder::ReverseStream::push_bytes(std::span<const std::byte> input) {
#if defined(SPIN_GENERATED_INNER) && defined(SPIN_GENERATED_OUTER)
    if(finished_ || revision_!=scratch_->owner->revision)
        throw std::logic_error("SPIN reverse stream is closed or its plan changed");
    if(input.size()>left_*1024-pending_) throw std::invalid_argument("SPIN excess stream input");
    if(input.empty()) return;
    const auto view=scratch_->streamAccess();
    const auto& p=*view.plan.certified22Plan;
    auto* carry=scratch_->carry();
    auto* partial=carry+detail::carryBytes;
    // Coefficients and routes walk backward. Each call reads its input
    // forward, and saves the six carry registers in aligned workspace storage.
    auto feed=[&](const std::byte* data,std::size_t epochs) {
        while(epochs) {
            // Full uses the same 22 MiB cached prefix as spin_reverse_split.
            constexpr std::size_t prefix=22*1024;
            const auto total=p.n/64;
            const auto split=total>prefix?total-prefix:0;
            const auto stop=p.bankedStores?total*region_/64:(left_>split?split:0);
            const auto n=std::min(epochs,left_-stop);
            const bool cached=p.bankedStores?((p.cachedRegions>>region_)&1):left_>split;
            auto kernel=cached ? spin_reverse_feedcached : spin_reverse_feedstream;
            kernel(reinterpret_cast<const Record*>(data),p.updates.data()+9*(left_-1),n,
                   reinterpret_cast<Record*>(view.work),p.routeBytes.data()+16*(left_-1),
                   reinterpret_cast<unsigned char*>(carry));
            data+=1024*n;
            epochs-=n;
            left_-=n;
            if(left_==stop && region_) --region_;
        }
    };
    if(pending_) {
        const auto take=std::min(1024-pending_,input.size());
        std::memcpy(partial+pending_,input.data(),take);
        input=input.subspan(take);
        pending_+=take;
        if(pending_!=1024) return;
        feed(partial,1);
        pending_=0;
    }
    const auto epochs=input.size()/1024;
    feed(input.data(),epochs);
    pending_=input.size()%1024;
    if(pending_) std::memcpy(partial,input.data()+epochs*1024,pending_);
    // The caller can suspend and resume on another core between pushes.
    _mm_sfence();
#else
    (void)input;
    throw std::logic_error("SPIN reverse stream unavailable");
#endif
}
std::size_t PreparedEncoder::ReverseStream::start_output(std::size_t count) {
    if(finished_ || left_ || revision_!=scratch_->owner->revision)
        throw std::logic_error("SPIN incomplete or stale reverse stream");
    if(!count || count%128) throw std::invalid_argument("SPIN output tile must contain whole 128-block groups");
    finished_=true;
    return scratch_->owner->spec.message_size;
}
void PreparedEncoder::ReverseStream::output(std::size_t first,void* out,std::size_t n) {
#if defined(SPIN_GENERATED_INNER) && defined(SPIN_GENERATED_OUTER)
    if(revision_!=scratch_->owner->revision) throw std::logic_error("SPIN plan changed during consumption");
    const auto view=scratch_->streamAccess();
    const auto& plan=view.plan;
    const auto group=first/128;
    const auto* in=reinterpret_cast<const Record*>(view.work);
    spin_transpose_outer_tile(in+group*detail::rs8::groupStride,static_cast<Record*>(out),
                              plan.field.data()+8*group,n/128);
#else
    (void)first;(void)out;(void)n;
#endif
}

static void turboTranspose(const detail::TurboBank& t,const std::byte* in,std::byte* out,detail::PreparedScratch& s) {
    detail::turboTranspose(t.kernel,reinterpret_cast<const detail::storage::block*>(in),
        reinterpret_cast<detail::storage::block*>(out),
        reinterpret_cast<detail::storage::block*>(s.turbo->bytes().data()),t.live);
}
static bool overlaps(const void* a,std::size_t na,const void* b,std::size_t nb) {
    const auto x=reinterpret_cast<std::uintptr_t>(a),y=reinterpret_cast<std::uintptr_t>(b);
    return x<=y?y-x<na:x-y<nb;
}
void PreparedEncoder::transpose_bytes(std::span<const std::byte> in,std::span<std::byte> out,Workspace& w) const {
    detail::checkedPreparedState(state_);
    if(overlaps(in.data(),in.size(),out.data(),out.size()))
        throw std::invalid_argument("SPIN buffers overlap; use transpose_inplace");
    if(!w.scratch_ || w.scratch_->streaming || w.scratch_->owner!=state_ || w.scratch_->width!=Width::Bits128)
        throw std::invalid_argument("SPIN prepared workspace mismatch");
    if(in.size()!=code_size()*16 || out.size()!=message_size()*16 || !in.data() || !out.data() ||
       reinterpret_cast<std::uintptr_t>(in.data())%16 || reinterpret_cast<std::uintptr_t>(out.data())%16)
        throw std::invalid_argument("SPIN prepared buffer geometry or alignment mismatch");
    auto& s=*w.scratch_;
    if(state_->full){state_->full->prepare_workspace(*s.full);state_->full->transpose_bytes(in,out,*s.full);}
    else turboTranspose(*state_->turbo,in.data(),out.data(),s);
}
PreparedEncoder::BitWorkspace::BitWorkspace(std::shared_ptr<detail::PreparedState> s)
    :scratch_(std::make_unique<detail::PreparedBitScratch>(std::move(s))) {}
PreparedEncoder::BitWorkspace::~BitWorkspace()=default;
PreparedEncoder::BitWorkspace::BitWorkspace(BitWorkspace&&) noexcept=default;
PreparedEncoder::BitWorkspace& PreparedEncoder::BitWorkspace::operator=(BitWorkspace&&) noexcept=default;
std::size_t PreparedEncoder::BitWorkspace::bytes() const noexcept {
    if(!scratch_)return 0;
    return scratch_->full?scratch_->full->bytes():scratch_->turbo->bytes();
}
PreparedEncoder::BitWorkspace PreparedEncoder::make_bit_workspace() const {
    detail::checkedPreparedState(state_);
    return BitWorkspace(state_);
}
void PreparedEncoder::transpose_bits(std::span<const std::uint64_t> in,std::span<std::uint64_t> out,BitWorkspace& w) const {
    detail::checkedPreparedState(state_);
    if(!w.scratch_ || w.scratch_->owner!=state_)
        throw std::invalid_argument("SPIN prepared bit workspace mismatch");
    auto& s=*w.scratch_;
    if(state_->full) {
        state_->full->prepare_bit_workspace(*s.full);
        state_->full->transpose_bits(in,out,*s.full);
        return;
    }
    if(in.size()!=code_size()/64 || out.size()!=message_size()/64 || !in.data() || !out.data())
        throw std::invalid_argument("SPIN bit transpose requires 2K input bits and K output bits");
    if(overlaps(in.data(),in.size()*8,out.data(),out.size()*8))
        throw std::invalid_argument("SPIN bit transpose buffers overlap");
    auto& t=*state_->turbo;
    detail::turboTransposeBits(t.kernel,in.data(),out.data(),t.live,t.bits,*s.turbo);
}
void PreparedEncoder::transpose_inplace_bytes(std::span<std::byte> buf,Workspace& w) const {
    detail::checkedPreparedState(state_);
    if(!w.scratch_ || w.scratch_->streaming || w.scratch_->owner!=state_ || w.scratch_->width!=Width::Bits128)
        throw std::invalid_argument("SPIN prepared workspace mismatch");
    if(buf.size()!=code_size()*16 || !buf.data() || reinterpret_cast<std::uintptr_t>(buf.data())%16)
        throw std::invalid_argument("SPIN prepared buffer geometry or alignment mismatch");
    auto& s=*w.scratch_;
    if(state_->full){state_->full->prepare_workspace(*s.full);state_->full->transpose_inplace_bytes(buf,*s.full);}
    else turboTranspose(*state_->turbo,buf.data(),buf.data(),s);
}
}
