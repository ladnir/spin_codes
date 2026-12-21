// Serial single-core comparison for the paper. All buffers are private to
// one process. The check mode compares every byte outside the timed runs.
#include <spin/Code.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
using Clock = std::chrono::steady_clock;
template<class F> static double medianUs(unsigned calls, F&& f) {
    for (int i = 0; i < 3; ++i) f();
    std::vector<double> t(calls);
    for (auto& x : t) { const auto a = Clock::now(); f(); x = std::chrono::duration<double, std::micro>(Clock::now() - a).count(); }
    std::nth_element(t.begin(), t.begin() + calls / 2, t.end()); return t[calls / 2];
}
static void fill(spin::Buffer& b, std::uint64_t s) {
    auto* p = b.bytes().data();
    for (std::size_t i = 0; i + 8 <= b.bytes().size(); i += 8) {
        s += 0x9e3779b97f4a7c15ULL; auto v = s;
        v = (v ^ (v >> 30)) * 0xbf58476d1ce4e5b9ULL; v = (v ^ (v >> 27)) * 0x94d049bb133111ebULL; v ^= v >> 31;
        std::memcpy(p + i, &v, 8);
    }
}
int main(int argc, char** argv) {
    try {
        if (argc != 4) throw std::invalid_argument("usage: forward K tout|tin|fwd|info|check calls");
        const std::size_t k = std::stoull(argv[1]); const std::string mode = argv[2]; const unsigned calls = std::stoul(argv[3]);
        if (!calls || calls % 2 == 0) throw std::invalid_argument("expected positive odd call count");
        const auto s0 = Clock::now();
        const spin::Code code({k, spin::Parameters::PacketRs8T64, 113, 113 ^ 0x9e3779b97f4a7c15ULL});
        const double setupMs = std::chrono::duration<double, std::milli>(Clock::now() - s0).count();
        std::cout << std::fixed << std::setprecision(4) << "turbo," << k << ',' << mode << ',';
        if (code.backend()!=spin::Backend::Avx512) throw std::runtime_error("AVX-512 required");
        if (mode == "check") {
            for (std::uint64_t seed : {113ULL, 211ULL, 7919ULL}) {
                const spin::CodeSpec spec{k, spin::Parameters::PacketRs8T64, seed, seed ^ 0x9e3779b97f4a7c15ULL};
                spin::Code test(spec), ref(spec, {spin::Backend::Reference});
                auto w=test.make_workspace(), rw=ref.make_workspace();
                spin::Buffer in(k*16), out(k*32), expected(k*32);
                fill(in, seed+800);
                ref.forward_bytes(in.bytes(),expected.bytes(),rw);
                for (auto stores : {spin::OutputStores::Streaming,spin::OutputStores::Cached}) {
                    test.forward_bytes(in.bytes(),out.bytes(),w,stores);
                    if (std::memcmp(out.bytes().data(),expected.bytes().data(),k*32)!=0)
                        throw std::runtime_error("reference mismatch");
                }
            }
            std::cout << "reference_ok=3 seeds,2 policies\n";
        } else if (mode == "info") {
            auto w = code.make_workspace(); auto wf = code.make_workspace(spin::Width::Bits128);
            std::cout << "setup_ms=" << setupMs << ",setup_MiB=" << code.setup_bytes() / 1048576.0
                      << ",workspace_MiB=" << w.bytes() / 1048576.0 << ",io_MiB=" << (3 * k * 16) / 1048576.0 << '\n';
        } else if (mode == "tout" || mode == "tin") {
            auto w = code.make_workspace(); spin::Buffer in(2 * k * 16), out(k * 16); fill(in, 913);
            const double us = mode == "tout"
                ? medianUs(calls, [&] { code.transpose_bytes(in.bytes(), out.bytes(), w); })
                : medianUs(calls, [&] { code.transpose_inplace_bytes(in.bytes(), w); });
            std::cout << "median_us=" << us << '\n';
        } else if (mode == "fwd") {
            auto w = code.make_workspace(spin::Width::Bits128); spin::Buffer in(k * 16), out(2 * k * 16); fill(in, 913);
            std::cout << "median_us=" << medianUs(calls, [&] { code.forward_bytes(in.bytes(), out.bytes(), w, spin::OutputStores::Streaming); }) << '\n';
            std::uint64_t checksum=0;
            for (auto x : out.bytes()) checksum=(checksum^std::uint8_t(x))*0x100000001b3ULL;
            std::cout << "checksum=" << std::hex << checksum << '\n';
        } else throw std::invalid_argument("mode");
        return 0;
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
