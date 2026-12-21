#pragma once
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <stdexcept>
#include <type_traits>

namespace spin {
// Stable identifier of the supplied map; it is part of the descriptor.
// SPIN 0.4 supports only Turbo SPIN (PacketRs8T64). Values 1-7 identified
// retired families (BCH-IMT, earlier packet profiles) and are not reused.
enum class Parameters : std::uint32_t { PacketRs8T64=8 };
// Portable is an optimized plain-C++ kernel for any 64-bit CPU; Reference is
// the literal oracle. Avx2 and Avx2Gfni need x86-64 AVX2 (and GFNI); Avx512
// needs AVX-512 F/VL/BW/DQ with VBMI and GFNI; Neon is AArch64.
enum class Backend { Automatic, Avx2, Avx512, Portable, Reference, Neon, Avx2Gfni };
enum class Width : unsigned { Bits128=16, Bits256=32, Bits512=64 };
enum class MemoryPolicy { Normal, PreferHugePages, Automatic };
// Forward output stores only; does not change the code or its descriptor.
// Streaming prefers non-temporal stores, with cached fallback where the backend
// or output alignment requires it. Cached uses ordinary stores for immediate reuse.
// Fresh hints that the destination is unlikely to be in cache. Backends
// without a dedicated fresh-output path handle it like Streaming.
enum class OutputStores { Streaming, Cached, Fresh };
struct CodeSpec {
    std::size_t message_size;
    Parameters parameters=Parameters::PacketRs8T64;
    // Turbo SPIN: eight RS[8,4] rows over GF(16), GF(2^32) column maps, and
    // the exact s22 inner at every size. route_seed selects routing and the
    // outer column maps; inner_seed selects GL22 updates. Natural sizes are
    // positive multiples of 128 (see valid_message_size); only explicitly
    // documented sizes have distance certificates.
    std::uint64_t route_seed=1;
    std::uint64_t inner_seed=2;
};
struct ExecutionOptions {
    Backend backend=Backend::Automatic;
    // Only 0 or 8 (the RS row count); the geometry is fixed.
    unsigned tile_rows=0;
};
// Optimized Turbo kernels this CPU (and build) can run. Every width encodes
// on any 64-bit CPU through the portable kernel.
struct Capabilities { bool avx2, avx2gfni, avx512; };
Capabilities capabilities() noexcept;
std::size_t message_alignment(Parameters);
bool valid_message_size(Parameters, std::size_t) noexcept;

namespace detail { struct Plan; struct Scratch; struct BitScratch; struct BufferAllocation; struct StreamAccess; }
class Code;

// Optional zero-initialized owned storage, independent of the selected family.
// Automatic (default): PreferHugePages for allocations >=16 MiB on supported
// platforms (currently Linux), Normal otherwise. Explicit overrides stay fixed.
// Normal: 64-byte alignment. PreferHugePages: 2 MiB alignment/rounding and
// best-effort Linux page advice during allocation, never during encoding.
class Buffer {
public:
    explicit Buffer(std::size_t bytes,MemoryPolicy=MemoryPolicy::Automatic);
    ~Buffer();
    Buffer(Buffer&&) noexcept;
    Buffer& operator=(Buffer&&) noexcept;
    Buffer(const Buffer&)=delete;
    Buffer& operator=(const Buffer&)=delete;
    std::span<std::byte> bytes() noexcept;
    std::span<const std::byte> bytes() const noexcept;
    std::size_t allocation_bytes() const noexcept;
private:
    std::unique_ptr<detail::BufferAllocation> allocation_;
};

// Move-only scratch. Retains its plan; moving/destroying Code handles is safe.
// One workspace per concurrent call. No allocation occurs during encoding.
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
    friend class Code;
    friend struct detail::StreamAccess;
    Workspace(std::shared_ptr<const detail::Plan>, Width, MemoryPolicy);
    std::unique_ptr<detail::Scratch> scratch_;
};

// Move-only scratch for bit-vector transposed encoding (Code::transpose_bits).
// Retains its plan. One workspace per concurrent call; no allocation occurs
// during encoding.
class BitWorkspace {
public:
    ~BitWorkspace();
    BitWorkspace(BitWorkspace&&) noexcept;
    BitWorkspace& operator=(BitWorkspace&&) noexcept;
    BitWorkspace(const BitWorkspace&)=delete;
    BitWorkspace& operator=(const BitWorkspace&)=delete;
    std::size_t bytes() const noexcept;
private:
    friend class Code;
    explicit BitWorkspace(std::shared_ptr<const detail::Plan>);
    std::unique_ptr<detail::BitScratch> scratch_;
};

// Immutable shared setup. Copying a handle shares the plan, not its scratch.
// Supplied half-rate codes: forward K -> 2K; transpose 2K -> K.
class Code {
public:
    using Workspace=spin::Workspace;
    explicit Code(CodeSpec, ExecutionOptions={});
    std::size_t message_size() const noexcept;
    std::size_t code_size() const noexcept;
    CodeSpec specification() const noexcept;
    Backend backend() const noexcept;
    std::size_t setup_bytes() const noexcept;
    // Canonical little-endian descriptor, version 1. Includes map and both seeds;
    // excludes backend, tile size, route packing, and store policy. Consumers choose the hash.
    std::array<std::byte,40> descriptor() const noexcept;
    bool supports_forward(Width=Width::Bits128) const noexcept;
    bool supports_transpose(Width=Width::Bits128) const noexcept;
    Workspace make_workspace(Width=Width::Bits128,MemoryPolicy=MemoryPolicy::Automatic) const;
    // Optional storage for exactly code_size() records at the selected width.
    Buffer make_buffer(Width=Width::Bits128,MemoryPolicy=MemoryPolicy::Automatic) const;
    // Rebind compatible 128-bit or packet scratch without clearing or allocating; otherwise
    // recreate it at the same width (128 bits if moved-from). No concurrent use.
    void prepare_workspace(Workspace&) const;

    // Byte views are the zero-copy foreign-buffer interface. Records are 16/32/64
    // bytes according to the workspace; buffers require 16-byte alignment.
    // Exact sizes only, no overlap. Wider records apply the same map lane-wise.
    // Forward supports every width; transpose is 128-bit only.
    // Streaming is the default for large outputs. Use Cached when the next stage
    // immediately reuses a cache-resident result. Alignment is checked separately:
    // streaming stores use the backend's required alignment, otherwise cached stores.
    // Buffer supplies 64-byte alignment, sufficient for every streaming backend.
    // Owned scratch handling is unchanged; streaming writes are fenced before return.
    void forward_bytes(std::span<const std::byte>, std::span<std::byte>, Workspace&,
                       OutputStores=OutputStores::Streaming) const;
    void transpose_bytes(std::span<const std::byte>, std::span<std::byte>, Workspace&) const;
    // Exactly 2K 128-bit records; overwrite the first K and preserve the suffix.
    void transpose_inplace_bytes(std::span<std::byte>, Workspace&) const;

    // Bit-vector transposed encoding: the same map as transpose, on one bit per
    // position. Bit i of a vector is bit i%64 of word i/64. Input is exactly
    // code_size()/64 words (2K bits), output message_size()/64 words (K bits),
    // no overlap. For every bit lane j, the result equals bit j of the 128-bit
    // record transpose. The first workspace builds the plan's bit tables once
    // (routing inverse, coefficient lanes); later workspaces share them.
    BitWorkspace make_bit_workspace() const;
    // Rebind a bit workspace of the same geometry to this plan without
    // reallocating its scratch; otherwise recreate it.
    void prepare_bit_workspace(BitWorkspace&) const;
    void transpose_bits(std::span<const std::uint64_t> in, std::span<std::uint64_t> out, BitWorkspace&) const;

    template<class E> void forward(std::span<const E> in, std::span<E> out, Workspace& w,
                                  OutputStores stores=OutputStores::Streaming) const {
        check_record<E>(w);
        if(in.size()!=message_size() || out.size()!=code_size())
            throw std::invalid_argument("SPIN forward element count mismatch");
        forward_bytes(std::as_bytes(in), std::as_writable_bytes(out), w, stores);
    }
    template<class E> void transpose(std::span<const E> in, std::span<E> out, Workspace& w) const {
        check_record<E>(w);
        if(in.size()!=code_size() || out.size()!=message_size())
            throw std::invalid_argument("SPIN transpose element count mismatch");
        transpose_bytes(std::as_bytes(in), std::as_writable_bytes(out), w);
    }
    template<class E> void transpose_inplace(std::span<E> buffer, Workspace& w) const {
        check_record<E>(w);
        if(buffer.size()!=code_size())throw std::invalid_argument("SPIN inplace element count mismatch");
        transpose_inplace_bytes(std::as_writable_bytes(buffer), w);
    }
private:
    std::shared_ptr<const detail::Plan> plan_;
    template<class E> static void check_record(const Workspace& w) {
        static_assert(std::is_trivially_copyable_v<E>);
        static_assert(sizeof(E)==16 || sizeof(E)==32 || sizeof(E)==64);
        if(sizeof(E)!=static_cast<unsigned>(w.width()))
            throw std::invalid_argument("SPIN record width does not match workspace");
    }
    detail::Scratch& check_workspace(Workspace&) const;
};
}
