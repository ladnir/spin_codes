// Two local Silent OT endpoints on one core, using unmodified libOTe backends.
// Compile with the libOTe frontend's flags and static libraries.
#include "libOTe/TwoChooseOne/Silent/SilentOtExtSender.h"
#include "libOTe/TwoChooseOne/Silent/SilentOtExtReceiver.h"
#include "coproto/Socket/LocalAsyncSock.h"
#include "macoro/when_all.h"
#include "macoro/sync_wait.h"
#include <chrono>
#include <iostream>
#include <vector>
using namespace osuCrypto;
using Clock = std::chrono::steady_clock;

static void supply(SilentOtExtSender& s, SilentOtExtReceiver& r, PRNG& rng, block delta) {
    const auto count = s.baseCount();
    std::vector<std::array<block,2>> pairs(count.mBaseOtCount);
    for (auto& p : pairs) { p[0] = rng.get(); p[1] = rng.get(); }
    std::vector<block> a(count.mBaseVoleCount), b(a.size());
    BitVector c(a.size());
    c.randomize(rng);
    for (u64 i = 0; i < a.size(); ++i) {
        b[i] = rng.get();
        a[i] = b[i] ^ (c[i] ? delta : ZeroBlock);
    }
    s.setBaseCors(pairs, b, delta);
    auto choices = r.sampleBaseChoiceBits(rng);
    if (choices.size() != pairs.size()) throw std::runtime_error("Base OT count");
    std::vector<block> selected(choices.size());
    for (u64 i = 0; i < selected.size(); ++i) selected[i] = pairs[i][choices[i]];
    r.setBaseCors(selected, choices, a, c);
}

int main(int argc, char** argv) try {
    if (argc != 5) throw std::invalid_argument("code regular|stationary logK trials");
    const std::string label = argv[1], mode = argv[2];
    const unsigned power = std::stoul(argv[3]), trials = std::stoul(argv[4]);
    if (power < 13 || power > 24 || trials == 0 || !(trials & 1))
        throw std::invalid_argument("size or trial count");
    const u64 k = 1ull << power;
    auto type = label == "ba8" ? MultType::BlkAcc3x8 :
                label == "ba32" ? MultType::BlkAcc3x32 :
                label == "rm" ? MultType::BinaryBAA :
                label == "spin" ? MultType::Spin : throw std::invalid_argument("code");
    auto noise = mode == "regular" ? SdNoiseDistribution::Regular :
                 mode == "stationary" ? SdNoiseDistribution::Stationary :
                 throw std::invalid_argument("noise");
    SilentOtExtSender s;
    SilentOtExtReceiver r;
    PRNG ps(block(1,4)), pr(block(3,7)), bases(block(17,19));
    const block delta(345,679);
    s.configure(k, 2, 1, SilentSecType::SemiHonest, noise, type);
    r.configure(k, 2, 1, SilentSecType::SemiHonest, noise, type);
    s.mB.reserve(s.mNoiseVecSize);
    r.mA.reserve(r.mNoiseVecSize);
    std::vector<std::array<block,2>> sent(k);
    std::vector<block> received(k);
    BitVector choices(k);
    auto sockets = cp::LocalAsyncSocket::makePair();
    std::cout << "round,k,n,partitions,leaves,base_ot,base_vole,sent,returned,prehash_ns,hash_ns,total_ns\n";
    for (int i = -5; i < int(trials); ++i) {
        const auto count = s.baseCount();
        supply(s, r, bases, delta);
        const auto fromS = sockets[0].bytesSent(), fromR = sockets[1].bytesSent();
        const auto start = Clock::now();
        auto ts = s.silentSendInplace(delta, k, ps, sockets[0]);
        auto tr = r.silentReceiveInplace(k, pr, sockets[1], ChoiceBitPacking::True);
        auto done = macoro::sync_wait(macoro::when_all_ready(std::move(ts), std::move(tr)));
        std::get<0>(done).result();
        std::get<1>(done).result();
        const auto mid = Clock::now();
        s.hash(sent, ChoiceBitPacking::True, true);
        r.hash(choices, received, ChoiceBitPacking::True);
        const auto end = Clock::now();
        for (u64 j = 0; j < k; ++j)
            if (received[j] != sent[j][choices[j]]) throw std::runtime_error("OT mismatch");
        const auto ns = [](auto d) { return std::chrono::duration_cast<std::chrono::nanoseconds>(d).count(); };
        std::cout << i << ',' << k << ',' << s.mNoiseVecSize << ',' << s.mNumPartitions
                  << ',' << s.mSizePer << ',' << count.mBaseOtCount << ',' << count.mBaseVoleCount
                  << ',' << sockets[0].bytesSent()-fromS << ',' << sockets[1].bytesSent()-fromR
                  << ',' << ns(mid-start) << ',' << ns(end-mid) << ',' << ns(end-start) << '\n';
    }
    std::cerr << "verified " << trials + 5 << " batches\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
