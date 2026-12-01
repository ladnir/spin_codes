// Paper campaign harness: precomputed Turbo SPIN (PacketRs8T64) in-place
// transposed encoding through the public spin::Code API (2K records in, the
// first K receive the result; input is not restored between calls). One setup seed per process;
// 5 warmups, then `calls` timed full calls. Setup, allocation and input
// filling are outside the timer. Prints the median and p10/p90 in us and an
// output checksum. Run serially, never beside other benchmarks.
#include <spin/Code.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    try {
        if (argc != 4 && argc != 5) throw std::invalid_argument("usage: turbo_transpose_bench K seed calls [huge]");
        const auto policy = argc == 5 && std::string(argv[4]) == "huge" ? spin::MemoryPolicy::PreferHugePages : spin::MemoryPolicy::Automatic;
        const std::size_t k = std::stoull(argv[1]);
        const std::uint64_t seed = std::stoull(argv[2]);
        const std::size_t calls = std::stoull(argv[3]);
        const spin::Code code({k, spin::Parameters::PacketRs8T64, seed, seed ^ 0x9e3779b97f4a7c15ULL});
        auto w = code.make_workspace(spin::Width::Bits128, policy);
        spin::Buffer in(2 * k * 16, policy);
        std::uint64_t s = seed;
        auto* bytes = in.bytes().data();
        for (std::size_t i = 0; i < in.bytes().size(); i += 8) {
            s += 0x9e3779b97f4a7c15ULL; auto v = s;
            v = (v ^ (v >> 30)) * 0xbf58476d1ce4e5b9ULL; v = (v ^ (v >> 27)) * 0x94d049bb133111ebULL; v ^= v >> 31;
            std::memcpy(bytes + i, &v, 8);
        }
        for (int i = 0; i < 5; ++i) code.transpose_inplace_bytes(in.bytes(), w);
        std::vector<double> t(calls);
        for (auto& x : t) {
            const auto a = std::chrono::steady_clock::now();
            code.transpose_inplace_bytes(in.bytes(), w);
            x = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - a).count();
        }
        std::uint64_t sum = 0;
        for (std::size_t i = 0; i < k * 16; i += 8) {
            std::uint64_t v; std::memcpy(&v, in.bytes().data() + i, 8); sum = (sum ^ v) * 0x100000001b3ULL;
        }
        auto q = [&](double p) { auto v = t; auto n = std::size_t(p * double(v.size() - 1));
            std::nth_element(v.begin(), v.begin() + n, v.end()); return v[n]; };
        std::cout << "turbo," << k << ',' << seed << ',' << calls << ',' << std::fixed << std::setprecision(4)
                  << q(0.5) << ',' << q(0.1) << ',' << q(0.9) << ',' << std::hex << sum << '\n';
        return 0;
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
