// Test-only. Disable the Full stream on either pinned worker.
#include <cstdlib>
#include <sched.h>
extern "C" bool __real__ZN4spin15PreparedEncoder20supports_full_streamEm(std::size_t);
extern "C" bool __wrap__ZN4spin15PreparedEncoder20supports_full_streamEm(std::size_t k) {
    const char* cpu=std::getenv("BINARY_TEST_FALLBACK_CPU");
    return cpu && std::atoi(cpu)!=sched_getcpu() &&
           __real__ZN4spin15PreparedEncoder20supports_full_streamEm(k);
}
