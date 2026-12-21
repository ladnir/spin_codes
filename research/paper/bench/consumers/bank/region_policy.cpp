// Linux x86-64 static-link experiment. Use the same headers as libspin.a.
// Only store hints change. The real encoder owns setup, scratch and all routing.
#include <spin/PreparedEncoder.h>
#include "kernels/SetupRandom.h"
#include "kernels/Block.h"
#include <algorithm>
#include <array>
#include <numeric>

namespace {
using Block = spin::detail::storage::block;
using Encoder = spin::PreparedEncoder;
constexpr unsigned cached = BANK_CACHED_REGIONS;
static_assert(cached <= 64);
struct Policy { bool enabled; std::uint64_t mask; };
thread_local Policy active{};
#ifdef BANK_TEST
unsigned hits = 0;
#endif

// Refresh permutes 64 equally sized regions, then rotates within each one.
// Reproduce just the public region permutation, keeping the first 'cached'
// source regions in cache regardless of their position in the traversal.
std::uint64_t regionMask(std::uint64_t seed) {
    if constexpr (!cached) return 0;
    using namespace spin::detail::kernel::setup;
    Words words(seed ^ 0x62616e6b726f7574ULL);
    std::array<unsigned, 64> source;
    std::iota(source.begin(), source.end(), 0u);
    for (unsigned n = 64; n > 1; --n)
        std::swap(source[n - 1], source[mulhi(words(), n)]);
    std::uint64_t result = 0;
    for (unsigned i = 0; i < 64; ++i)
        result |= std::uint64_t(source[i] < cached) << i;
    return result;
}
struct Guard {
    Policy previous = active;
    ~Guard() { active = previous; }
};
}

extern "C" {
void actual(const Encoder*, std::span<std::byte>, Encoder::Workspace&)
    asm("__real__ZNK4spin15PreparedEncoder23transpose_inplace_bytesESt4spanISt4byteLm18446744073709551615EERNS0_9WorkspaceE");
void measure(const Encoder*, std::span<std::byte>, Encoder::Workspace&)
    asm("__wrap__ZNK4spin15PreparedEncoder23transpose_inplace_bytesESt4spanISt4byteLm18446744073709551615EERNS0_9WorkspaceE");
void measure(const Encoder* enc, std::span<std::byte> data, Encoder::Workspace& work) {
    Guard guard;
    active = {};
    if (enc->message_size() == (1u << 20) &&
        enc->setup_options().mode == spin::SetupMode::BankedHeuristic)
        active = {true, regionMask(enc->specification().route_seed)};
    actual(enc, data, work);
}

void __real_spin_reverse_split(const Block*, const std::uint64_t*, std::size_t, Block*, const std::uint32_t*);
void bench_reverse_by_region(const Block*, const std::uint64_t*, std::size_t, Block*, const std::uint32_t*, std::uint64_t);
void __wrap_spin_reverse_split(const Block* input, const std::uint64_t* updates, std::size_t epochs,
                               Block* scratch, const std::uint32_t* route) {
    if (active.enabled && epochs == 32768) {
#ifdef BANK_TEST
        ++hits;
#endif
        bench_reverse_by_region(input, updates, epochs, scratch, route, active.mask);
    } else {
        __real_spin_reverse_split(input, updates, epochs, scratch, route);
    }
}
}

#ifdef BANK_TEST
#include <cstring>
#include <iostream>
#include <vector>
int main() {
    using namespace spin;
    constexpr auto bank = SetupMode::BankedHeuristic;
    for (const auto mode : {SetupMode::Full, bank}) {
        for (std::size_t k : {1u << 19, 1u << 20, 1u << 21}) {
            const bool target = k == (1u << 20) && mode == bank;
            Encoder enc({k, Parameters::PacketRs8T64, 41, 73}, {mode});
            auto w = enc.make_workspace();
            std::vector<std::byte> a(32*k+64), b(a.size());
            for (unsigned i = 0; i < (target ? 32u : 2u); ++i) {
                if (i) enc.setCodeSeed({19+i*37, 1234567+i});
                const auto offset = 16*(i%4);
                auto x = std::span(a).subspan(offset,32*k);
                auto y = std::span(b).subspan(offset,32*k);
                for (std::size_t j = 0; j < x.size(); ++j)
                    x[j] = std::byte((j*31 + (j>>9)*17 + i) & 255);
                std::memcpy(y.data(), x.data(), x.size());
                const auto before = hits;
                const auto desc = enc.descriptor();
                actual(&enc,x,w);
                enc.transpose_inplace_bytes(y,w);
                if (hits != before + unsigned(target) || desc != enc.descriptor() || a != b)
                    return 1;
            }
        }
    }
    std::cout << "42 byte comparisons passed, " << hits << " region calls\n";
}
#endif
