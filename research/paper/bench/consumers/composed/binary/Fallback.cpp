// Test-only linker shim. Emulate a peer built without the generated
// reverse kernels on one pinned worker, preserving the actual OT code.
#include <cstdlib>
#include <sched.h>
extern "C" bool __real__ZNK4spin15PreparedEncoder23supports_reverse_streamEv(const void*);
extern "C" bool __wrap__ZNK4spin15PreparedEncoder23supports_reverse_streamEv(const void* encoder) {
    const char* cpu=std::getenv("BINARY_TEST_FALLBACK_CPU");
    return cpu && std::atoi(cpu)!=sched_getcpu() &&
           __real__ZNK4spin15PreparedEncoder23supports_reverse_streamEv(encoder);
}
