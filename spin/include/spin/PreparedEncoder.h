#pragma once
#include "Code.h"

namespace spin {
enum class SetupMode : std::uint32_t { Full=0, BankedHeuristic=1 };
// Scratch stores during a banked block transpose. Automatic favors reuse
// between calls. Streaming hints that other work competes for the same cache.
enum class BankedScratchPolicy { Automatic, Streaming };
struct CodeSeed {
    std::uint64_t route=1, inner=2;
    bool operator==(const CodeSeed&) const=default;
};
struct SetupOptions {
    SetupMode mode=SetupMode::Full;
    std::uint64_t bank_seed=0x5350494e42414e4bULL;
};
namespace detail { struct PreparedState; struct PreparedScratch; struct PreparedBitScratch; }

// Mutable, move-only setup controller for transposed encoding. Code remains the
// immutable forward/transpose API. Refresh requires exclusive access;
// encoding is concurrent with distinct workspaces only.
class PreparedEncoder {
public:
    class Workspace {
    public:
        ~Workspace();
        Workspace(Workspace&&) noexcept;
        Workspace& operator=(Workspace&&) noexcept;
        Workspace(const Workspace&)=delete;
        Workspace& operator=(const Workspace&)=delete;
        std::size_t bytes() const noexcept;
        Width width() const noexcept;
    private:
        friend class PreparedEncoder;
        Workspace(std::shared_ptr<detail::PreparedState>,Width,MemoryPolicy);
        std::unique_ptr<detail::PreparedScratch> scratch_;
    };
    // Scratch for transpose_bits; see Code::transpose_bits.
    class BitWorkspace {
    public:
        ~BitWorkspace();
        BitWorkspace(BitWorkspace&&) noexcept;
        BitWorkspace& operator=(BitWorkspace&&) noexcept;
        BitWorkspace(const BitWorkspace&)=delete;
        BitWorkspace& operator=(const BitWorkspace&)=delete;
        std::size_t bytes() const noexcept;
    private:
        friend class PreparedEncoder;
        explicit BitWorkspace(std::shared_ptr<detail::PreparedState>);
        std::unique_ptr<detail::PreparedBitScratch> scratch_;
    };
    explicit PreparedEncoder(CodeSpec,SetupOptions={},ExecutionOptions={});
    ~PreparedEncoder();
    PreparedEncoder(PreparedEncoder&&) noexcept;
    PreparedEncoder& operator=(PreparedEncoder&&) noexcept;
    PreparedEncoder(const PreparedEncoder&)=delete;
    PreparedEncoder& operator=(const PreparedEncoder&)=delete;
    // Same seed is a no-op. Full replaces sampled setup; BankedHeuristic updates
    // wrappers/masks in place without allocation or rebuilding the bank.
    void setCodeSeed(CodeSeed);
    // Like setCodeSeed, requires exclusive access. Persists across refreshes.
    // A performance hint only. Does not change the descriptor or the map.
    void setBankedScratchPolicy(BankedScratchPolicy);
    CodeSpec specification() const noexcept;
    SetupOptions setup_options() const noexcept;
    std::size_t message_size() const noexcept;
    std::size_t code_size() const noexcept;
    std::size_t setup_bytes() const noexcept;
    Backend backend() const noexcept;
    bool supports_transpose(Width=Width::Bits128) const noexcept;
    // Version 2 includes setup mode, bank seed, and bank-family revision.
    // Execution backend and workspace layout do not identify the binary map.
    std::array<std::byte,56> descriptor() const noexcept;
    Workspace make_workspace(Width=Width::Bits128,MemoryPolicy=MemoryPolicy::Automatic) const;
    // Input arrives last epoch first, in natural order within each 64-record
    // epoch. The stream borrows its workspace exclusively until destruction.
    // Keep the workspace alive and the plan fixed. No input span is retained.
    class ReverseStream {
    public:
        ReverseStream(const ReverseStream&)=delete;
        ReverseStream& operator=(const ReverseStream&)=delete;
        ~ReverseStream();
        template<class E> void push(std::span<const E> input) {
            static_assert(std::is_trivially_copyable_v<E> && sizeof(E)==16);
            push_bytes(std::as_bytes(input));
        }
        // Supply exactly 2K blocks (including padding) before finishing.
        // Each synchronous callback receives (offset, borrowed output tile).
        template<class E,class Consumer>
        void finish(std::span<E> tile,Consumer&& consume) {
            static_assert(std::is_trivially_copyable_v<E> && sizeof(E)==16);
            const auto size=start_output(tile.size());
            for(std::size_t pos=0;pos<size;) {
                const auto n=tile.size()<size-pos?tile.size():size-pos;
                output(pos,tile.data(),n);
                consume(pos,std::span<const E>(tile.data(),n));
                pos+=n;
            }
        }
    private:
        friend class PreparedEncoder;
        explicit ReverseStream(detail::PreparedScratch&);
        void push_bytes(std::span<const std::byte>);
        std::size_t start_output(std::size_t);
        void output(std::size_t,void*,std::size_t);
        detail::PreparedScratch* scratch_;
        std::size_t left_,pending_=0;
        std::uint64_t revision_;
        unsigned region_=63;
        bool finished_=false;
    };
    // Query before building a Full plan with the automatic backend.
    static bool supports_full_stream(std::size_t message_size) noexcept;
    bool supports_reverse_stream() const noexcept;
    ReverseStream reverse_stream(Workspace&) const;
    Buffer make_buffer(Width=Width::Bits128,MemoryPolicy=MemoryPolicy::Automatic) const;
    // After setCodeSeed, rebind Full scratch and release its previous setup
    // outside a critical path. Compatible scratch does not allocate. Encoding
    // also prepares automatically for existing callers. Banked scratch is unchanged.
    void prepare_workspace(Workspace&) const;
    void transpose_bytes(std::span<const std::byte>,std::span<std::byte>,Workspace&) const;
    // Bit-vector transpose of the current map (Code::transpose_bits contract).
    // The first bit workspace builds the bit tables; with BankedHeuristic setup,
    // setCodeSeed then refreshes them in place, O(K) without allocation.
    BitWorkspace make_bit_workspace() const;
    void transpose_bits(std::span<const std::uint64_t>,std::span<std::uint64_t>,BitWorkspace&) const;
    void transpose_inplace_bytes(std::span<std::byte>,Workspace&) const;
    template<class E> void transpose(std::span<const E> in,std::span<E> out,Workspace& w) const {
        static_assert(std::is_trivially_copyable_v<E> && sizeof(E)==16);
        if(in.size()!=code_size() || out.size()!=message_size())
            throw std::invalid_argument("SPIN prepared transpose element count mismatch");
        transpose_bytes(std::as_bytes(in),std::as_writable_bytes(out),w);
    }
    template<class E> void transpose_inplace(std::span<E> x,Workspace& w) const {
        static_assert(std::is_trivially_copyable_v<E> && sizeof(E)==16);
        if(x.size()!=code_size())
            throw std::invalid_argument("SPIN prepared inplace element count mismatch");
        transpose_inplace_bytes(std::as_writable_bytes(x),w);
    }
private:
    std::shared_ptr<detail::PreparedState> state_;
};
}
