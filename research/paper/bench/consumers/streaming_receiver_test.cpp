// Link as a standalone test with the patched libOTe frontend's compile and link flags.
#include "libOTe/TwoChooseOne/Silent/SilentOtExtReceiver.h"
#include "cryptoTools/Crypto/AES.h"
#include "cryptoTools/Crypto/PRNG.h"
#include <algorithm>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace osuCrypto;

int main() {
    constexpr u64 threshold = u64(1) << 20;
    constexpr u64 limit = threshold + 31;
    SilentOtExtReceiver r;
    r.mLpnMultType = MultType::Spin;
    std::vector<block> input(limit), expected(limit), result(limit + 8);
    PRNG rng(block(29, 41));
    rng.get(input.data(), input.size());
    const auto mask = AllOneBlock ^ OneBlock;
    for (u64 i = 0; i < limit; ++i)
        expected[i] = mAesFixedKey.hashBlock(input[i] & mask);

    u64 cases = 0;
    for (u64 n = threshold - 1; n <= limit; ++n) {
        r.mRequestNumOts = n;
        r.mA.resize(n);
        std::copy_n(input.data(), n, r.mA.data());
        BitVector choices(n);
        for (unsigned offset = 1; offset <= 5; ++offset) {
            const bool inPlace = offset == 5;
            auto* out = inPlace ? r.mA.data() : result.data() + offset;
            if (!inPlace) out[-1] = out[n] = AllOneBlock;
            // Poison the choice buffer so that missing writes cannot inherit valid bits.
            std::memset(choices.data(), offset % 2 ? 0xff : 0, (n + 7) / 8);
            r.hash(choices, span<block>(out, n), ChoiceBitPacking::True);
            if (!inPlace && (out[-1] != AllOneBlock || out[n] != AllOneBlock))
                throw std::runtime_error("receiver output guard overwritten");
            for (u64 i = 0; i < n; ++i) {
                if (out[i] != expected[i] || bool(choices[i]) != bool(input[i].get<u64>(0) & 1))
                    throw std::runtime_error("receiver hash or choice mismatch");
                if (!inPlace && r.mA[i] != input[i])
                    throw std::runtime_error("receiver input unexpectedly modified");
            }
            ++cases;
        }
    }
    std::cout << cases << " receiver hash and choice cases passed\n";
}

