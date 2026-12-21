#pragma once
// Benchmark-only counters. Each pinned worker owns its own cache lines.
// All times are elapsed nanoseconds and include scheduling interruptions.
#include <chrono>
#include <cstdint>
namespace tile_probe {
using clock=std::chrono::steady_clock;
inline std::int64_t now() {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(
        clock::now().time_since_epoch()).count();
}
struct alignas(64) Times {
    std::int64_t total=0,setup=0,internal=0,leaf=0,choice=0,io=0,push=0,finish=0,hash=0;
    std::uint64_t trees=0,width=0,padded=0;
    template<class Stream> void print(Stream& out) const {
        out<<" "<<trees<<" "<<width<<" "<<padded;
        for(auto t : {total,setup,internal,leaf,choice,io,push,finish-hash,hash,
                      total-setup-internal-leaf-choice-io-push-finish})
            out<<" "<<t;
    }
};
inline thread_local Times times;
}

