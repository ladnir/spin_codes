# SPIN encoding library

This standalone C++20 library implements Turbo SPIN
(`spin::Parameters::PacketRs8T64`), a half-rate binary linear code with fast
transposed and forward encoding. The library builds independently of libOTe,
Hypercat and the research workstreams. SPIN is [MIT licensed](LICENSE),
copyright Peter Rindal. [RS8.md](RS8.md) describes the construction, backends,
measurements, and distance certificates; [PROVENANCE.md](PROVENANCE.md)
records where the kernels came from.

Forward encoding maps K records to 2K records. Transposed encoding maps 2K
records to K records. Both apply the same binary matrix independently to each
bit of a record. The kernels use finite-field instructions internally to
evaluate that binary matrix; callers supply ordinary fixed-width binary records.

SPIN 0.4 supports only Turbo SPIN. The earlier families (paper SPIN with a
BCH[256,128] outer and IMT inner, identifiers 1-3, and the packet profiles
with identifiers 4-7) were removed together with bit-packed forward encoding
(`forward_bits`) and generic XOR element types (`Generic.h`). Their
identifiers are never reused; the last source tree containing them is commit
`584a7fb6`.

## Build and link

```sh
cmake -S spin -B out/spin -DCMAKE_BUILD_TYPE=Release
cmake --build out/spin -j2
ctest --test-dir out/spin --output-on-failure -j1
cmake --install out/spin --prefix /path/to/install
```

On Windows, install the Visual Studio C++ desktop tools and use an x64 build.
Python 3.9+ enables the generated kernels. From the repository root in PowerShell,
build, test and install with the Visual Studio generator.

```powershell
cmake -S spin -B out/win -A x64
cmake --build out/win --config Release --parallel
ctest --test-dir out/win -C Release --output-on-failure
cmake --install out/win --config Release --prefix "$PWD/out/install"
```

A consumer can use `add_subdirectory(path/to/spin)` or an installed package:

```cmake
find_package(spin 0.4 CONFIG REQUIRED)
target_link_libraries(my_target PRIVATE spin::spin)
```

The target exports C++20 and its public include directory, not ISA flags.
Public headers contain no SIMD types. Kernels are private and selected at
runtime: AVX-512, AVX2+GFNI, and AVX2 on x86-64, NEON on AArch64 (including
Apple silicon), and a portable C++ kernel everywhere else. Any little-endian
32- or 64-bit target with a C++20 compiler is supported; big-endian targets
are rejected at compile time.

`SPIN_PORTABLE=ON` builds the portable kernel alone: no ISA headers,
intrinsics, CPU feature detection or compiler builtins (the 64x64-bit high
multiply uses standard C++). It is for targets without a dedicated kernel and
for testing that path. `SPIN_ENABLE_AVX512=OFF` omits the AVX-512 objects.
`SPIN_TUNE=znver4` tunes GCC/Clang scheduling and AVX2 + GFNI prefetching
for Zen 4 without changing the required ISA. SPIN supports Linux/GCC,
macOS/Clang and Windows/MSVC. With a Visual Studio generator, use
`--config Release` for building and installing and `-C Release` for CTest.

### Choosing a kernel

On x86-64, Python 3.9+ also enables the generated AVX2 + GFNI path for
128-bit records. It works independently of AVX-512. Set
`SPIN_GENERATED_GFNI=ON` to require generation or `OFF` to use the original
intrinsics. The default `AUTO` selects generation on native builds when
Python is available. Generated AVX2 + GFNI kernels use C++ intrinsics by
default. To compare against the assembly reference, configure a separate
build with `-DSPIN_GFNI_ASM=ON` on Linux x86-64 or MSVC x64. This requires
a supported assembler and conflicts with `SPIN_GENERATED_INTRINSICS=ON`,
which selects generated C++ for all enabled stages. Plain AVX2, wider
records and AVX-512 retain their existing defaults.
Use [the isolated build](RS8.md#avx2--gfni) to measure this path on an
AVX-512 machine.

#### AVX-512

CMake reports the selected implementation for 128-bit forward and transposed
encoding. A native build with Python 3.9+ and the AVX-512 backend enabled
uses these defaults.

| Platform | Default | If the assembler is unavailable |
|---|---|---|
| Windows x64 with MSVC | Windows x64 assembly (`ml64`) | Generated C++ intrinsics |
| Linux x86-64 with GCC or Clang | Assembly | Built-in C++ kernels |

On Windows, look for `SPIN generated AVX-512 Windows x64 assembly (INNER + OUTER)`.
CMake checks that the assembler accepts the required instructions. Neither the
build machine nor the end user's CPU needs AVX-512. Without Python, both
platforms build the built-in C++ kernels, including AVX-512. The installed
package needs no generator or assembler. At runtime, `code.backend()` reports
the selected backend and SPIN chooses the kernel for the size and buffer layout.

| CMake setting | Effect |
|---|---|
| `SPIN_GENERATED_INNER=AUTO` and `SPIN_GENERATED_OUTER=AUTO` | Default. Select each stage automatically. |
| `ON` or `OFF` for either stage | Require generation or disable it for that stage. |
| `SPIN_GENERATED_INTRINSICS=ON` | Generate C++ intrinsics for enabled stages instead of assembly. |

**Upgrading an existing build** — CMake preserves earlier `OFF` settings.
Use a new build directory or reconfigure the existing one with
`-DSPIN_GENERATED_INNER=AUTO -DSPIN_GENERATED_OUTER=AUTO`.
See [kernel schedules](RS8.md#generated-kernel-schedules) for size cutoffs.

## Single-stream use

For 128-bit records, `make_buffer()` gives the output the 64-byte alignment
needed for the fast streaming path. Allocate buffers and a workspace once,
then reuse them across calls. The [runnable example](examples/basic/main.cpp)
uses the same API.

```cpp
#include <spin/Code.h>

spin::Code code({.message_size = 1u << 18, .route_seed = 17, .inner_seed = 41});
auto work = code.make_workspace();
spin::Buffer message(code.message_size() * 16);
auto encoded = code.make_buffer();

// Populate the K records in message before encoding.
code.forward_bytes(message.bytes(), encoded.bytes(), work);
// Read the 2K encoded records here before overwriting the first K.
code.transpose_inplace_bytes(encoded.bytes(), work);
```

Transpose preserves the last K records. Applying transpose after forward
does not recover the original message. After installing SPIN, run the example
from the repository root.

```sh
cmake -S spin/examples/basic -B out/example -DCMAKE_PREFIX_PATH=/path/to/install -DCMAKE_BUILD_TYPE=Release
cmake --build out/example --config Release
ctest --test-dir out/example -C Release -V
```

Caller-owned storage also works. Use 16-byte-aligned buffers of trivially
copyable 16-, 32-, or 64-byte records with `code.forward<Block>(message, encoded, work)`.
For the fast 128-bit path, align the output address to 64 bytes while keeping
each record 16 bytes wide. Other valid alignments automatically use a fallback.

`CodeSpec::parameters` defaults to `PacketRs8T64`, the only supported value.
For separate transpose buffers, use `code.transpose<Block>(input, output, work)`;
the ranges must not overlap. In-place transpose requires exactly 2K 128-bit
records.

`Code` is an immutable shared handle. Copying it shares the plan. Moving or
destroying a handle does not invalidate its workspaces; each workspace retains
ownership of the plan. A workspace is move-only and belongs to the plan that
created it; another independently constructed plan is not interchangeable,
even with equal seeds. For successive maps, call `next.prepare_workspace(work)`
before encoding with `next`: scratch of the same size and width is rebound
without allocation or clearing; other workspaces are recreated.

Use one workspace per simultaneous call. Encoding does not allocate, resize
scratch, copy whole input buffers, or start threads. The checked interface
rejects bad lengths, overlap, alignment, and mismatched workspaces before
encoding. Invalid arguments throw `std::invalid_argument`; an explicitly
requested backend that the CPU or build lacks throws `std::runtime_error`.

## Sizes, backends and capabilities

K may be any positive multiple of 128 up to 132,152,832
(`message_alignment` returns 128; `valid_message_size` is the allocation-free
check). The library never rounds K. Accepting a size is not a distance claim:
only the sizes listed in [RS8.md](RS8.md#certificate-scope) have certificates.

`ExecutionOptions::backend` selects an implementation of the same seeded map:
`Automatic` (default) picks the first available of `Avx512`, `Avx2Gfni`,
`Avx2`, `Neon`, `Portable`; `Reference` is the literal oracle. Backend choice
never changes the map or descriptor. `tile_rows` accepts only 0 or 8.

`capabilities()` reports which optimized kernels this CPU and build can run
(`avx2`, `avx2gfni`, `avx512`). Every record width is supported on every CPU
through the portable kernel; `Code::supports_forward(width)` and
`supports_transpose(width)` answer for a particular code.

| Operation | Record widths |
|---|---|
| Forward (K -> 2K) | 128, 256, 512 bits |
| Transpose (2K -> K), separate or in place | 128 bits |

## Wide records, output stores and foreign buffers

For 256- or 512-bit records, create a workspace with `Width::Bits256` or
`Width::Bits512` and call `forward<Record>(...)`. Each record holds two or
four adjacent 128-bit lanes; input and output use the same coordinate-major
layout. Only 16-byte external alignment is required.

Forward calls take an output-store preference:

```cpp
// Stream a large codeword that will be consumed after a batch of encodings.
code.forward_bytes(message, encoded, workspace, spin::OutputStores::Streaming);
// Keep an immediately consumed result in cache.
code.forward_bytes(message, encoded, workspace, spin::OutputStores::Cached);
```

`Streaming` (the default) requests non-temporal output stores where the
kernel and alignment allow them, and ordinary stores otherwise. `Cached`
forces ordinary stores. The choice is per call and changes neither the
encoded bytes nor the descriptor; streaming writes are fenced before return.
Use `OutputStores::Fresh` for a destination unlikely to be resident in cache,
such as a sequence of separate output buffers larger in total than L3.
For 64-byte aligned output and 128-bit records, the generated AVX-512
path with both stages enabled uses the existing workspace through K = 262144.
It scatters there and streams 14 of every 16 final cache lines directly
to the destination. For larger K the generated scatter keeps 4 of 32
output pairs cached through K = 3145728, then streams all pairs.
Other paths treat this hint like `Streaming`. It can slow repeated writes to
a small, resident buffer. The default remains `Streaming`.
Measure the complete consumer workload, including subsequent reads, when
choosing.

`forward_bytes`, `transpose_bytes`, and `transpose_inplace_bytes` accept
zero-copy byte views; this is the boundary for foreign record types and
language bindings. Sizes are in bytes and the workspace fixes the record width.

## Bit-vector transposed encoding

A 128-bit record transpose is 128 independent copies of one binary map, one
per bit lane. `transpose_bits` (since 0.4.1) applies that map to a single bit per
position, for example a choice-bit vector, at a fraction of the record cost
(one Ryzen 9 7950X core: 0.15 ms against 0.47 ms at K = 2^18, 0.62 ms
against 2.90 ms at K = 2^20):

```cpp
auto bits=code.make_bit_workspace();
std::vector<std::uint64_t> in(code.code_size()/64), out(code.message_size()/64);
code.transpose_bits(in, out, bits); // 2K bits -> K bits
```

Bit i is bit `i%64` of word `i/64`. For every lane j the result equals bit j
of `transpose`. The first bit workspace builds the plan's bit tables (routing
inverse and coefficient lanes, about 0.7 MiB at K = 2^18); later workspaces
share them. `PreparedEncoder` offers the same calls; with `BankedHeuristic`
setup, `setCodeSeed` refreshes the bit tables in place. AVX-512 runs a GFNI
kernel; every other backend runs a portable kernel with the same output.

## Repeated transposed encoding and seed updates

For successive code seeds, use the move-only `PreparedEncoder` and choose the
setup mode when constructing it:

```cpp
#include <spin/PreparedEncoder.h>

spin::PreparedEncoder encoder(
    {.message_size=1u<<18},
    {.mode=spin::SetupMode::BankedHeuristic, .bank_seed=913});
auto work=encoder.make_workspace();

encoder.setCodeSeed({.route=17, .inner=29});
encoder.transpose_inplace<Block>(encoded, work); // Exactly 2K records.
```

| Mode | Seed update | Reused across updates |
|---|---|---|
| `Full` (default) | Rebuild the exact seeded setup | Compatible workspace allocations |
| `BankedHeuristic` | Reorder the bank's routing regions and inner updates; fresh outer scalars | Bank and all workspace allocations |

`setCodeSeed` is a no-op for identical seeds. Banked refresh allocates
nothing and does O(K) copying. `bank_seed` fixes the bank; replace the encoder
to change the bank, mode, or geometry. Both parties must agree on these
settings and the current seeds. After a `Full` refresh,
`encoder.prepare_workspace(work)` rebinds scratch and releases the previous
setup outside the timed call; encoding also does this automatically.

Banked setup samples a correlated family (one bank reused across codes) that
the distance certificates do not cover; use `Full` where the certificate is
required. Refresh requires exclusive access to the encoder; encoding permits
concurrent calls with distinct workspaces.

### Banked transpose scratch

With generated AVX-512 kernels and 2¹⁹ ≤ K ≤ 2²¹, the 128-bit banked
transpose selects scratch stores by region. The default `Automatic` policy
keeps up to about 18 MiB of destinations cached across route refreshes.
It streams all regions once the input reaches 40 MiB. These thresholds
come from [stationary OT measurements on Zen 4](../research/paper/bench/consumers/NATIVE.md).

When two large workspaces take turns on the same core, try
`encoder.setBankedScratchPolicy(spin::BankedScratchPolicy::Streaming)`.
Switch back with `spin::BankedScratchPolicy::Automatic`. Set this hint
under exclusive access. It persists across seed changes, needs no new
workspace, and leaves the descriptor and encoded bytes unchanged. Each
party may choose independently. Other kernels and sizes retain their
existing store policies. The setter rejects `Full` setup.

### Feeding a transpose in tiles

Both `Full` and `BankedHeuristic` support tiled input for 128-bit records
with both generated AVX-512 stages and 2¹⁹ ≤ K ≤ 2²¹. For an existing plan,
check `encoder.supports_reverse_stream()` before choosing the input layout.
With `Full` and the automatic backend, the equivalent preflight query is
`spin::PreparedEncoder::supports_full_stream(k)`. It lets a producer agree
on the layout with its peer while the application prepares the plan.
The stream consumes the last 64-record epoch first, preserving lane order
within each epoch. To reproduce the ordinary transpose of a natural-order
input of length 2K, supply the records as follows.

```cpp
// input is a std::span<const Block> of 2K records.
// tile is a reusable std::span<Block> of e.g. 16384 records.
auto stream = encoder.reverse_stream(work);
for (auto end = input.size(); end != 0; end -= 64)
    stream.push(input.subspan(end - 64, 64));
stream.finish(tile, [&](std::size_t offset, std::span<const Block> part) {
    consume(offset, part);
});
```

In a pipeline, generate directly in this order and push many epochs at
once. Push boundaries can split epochs. Include any padding in the 2K
records. The workspace reserves 1,408 extra bytes for carry and a partial
epoch. Each push releases its input on return. After all input arrives,
`finish` writes K records in ascending order through a nonempty tile whose
capacity is a multiple of 128. Consume each span synchronously before the
next overwrite. The final span can be shorter.

Keep the plan fixed and the workspace alive and exclusive until the stream
is destroyed, even after `finish`. Destroying an unfinished stream releases
the workspace for reuse. The [regular OT](../research/paper/bench/consumers/composed/binary/regular/README.md)
and [stationary OT](../research/paper/bench/consumers/composed/README.md)
examples apply the same input permutation at both endpoints.

## Identity and memory

`Code::descriptor()` returns 40 canonical little-endian bytes for hashing:

| Byte offset | Content |
|---:|---|
| 0 | Four-byte tag `SPIN` |
| 4 | 32-bit descriptor version, 1 |
| 8 | 32-bit parameter identifier, 8 |
| 12 | Four reserved zero bytes |
| 16 | 64-bit K |
| 24 | 64-bit route seed |
| 32 | 64-bit inner seed |

`PreparedEncoder::descriptor()` returns 56 bytes: the same fields with version
2 at offset 4 and the setup mode at 12, then the bank seed at 40 and the
bank-family revision (1) at 48; both are zero for `Full`. Backend, tile size,
and store policy never affect a descriptor. A changed realized map requires a
new identifier or version, not a silent implementation update; these
descriptors are unchanged from SPIN 0.3.

`setup_bytes()` and `workspace.bytes()` report owned storage capacities.
Owned buffers and scratch default to `MemoryPolicy::Automatic`: allocations of
at least 16 MiB use 2 MiB-aligned storage with best-effort Linux huge-page
advice; smaller ones keep 64-byte alignment. `Normal` and `PreferHugePages`
override this. Preparation never advises caller-owned buffers.

## Validation

`spin_rs8_test` checks every backend against the literal oracle (CTests
`spin_rs8`, `spin_rs8_avx2`, `spin_rs8_gfni`, `spin_rs8_portable`,
`spin_rs8_neon`; each skips where its ISA is absent): fixed known answers,
natural sizes and overflow bounds, forward/transpose adjoints at every width,
in-place suffix preservation, buffer guards, descriptors, retired identifiers,
workspace ownership and rebinding, allocation-free encoding, and both prepared
modes. `spin_turbo_setup_test` checks that every setup path produces
bit-identical tables. `spin_bits_test` checks `transpose_bits` against bit
lanes 0, 1, 63, 64 and 127 of the record transpose on every backend the CPU
runs, at natural sizes from 128 to 65,536, on dense and sparse inputs, for
`Code` and both prepared modes across reseeds, with allocation-free calls.
`tests/consumer` builds the example and checks that consumer-owned types
work with both the installed package and an embedded source tree. The full suite
passes on x86-64 (default and `SPIN_PORTABLE`) and on AArch64 (NEON and
`SPIN_PORTABLE`, cross-built and run under QEMU).

`SPIN_BUILD_BENCHMARKS=ON` builds `spin_turbo_backends_bench`,
`spin_setup_once_bench`, and (with AVX-512) `spin_rs8_stages_bench`. Run
benchmarks one at a time on an otherwise idle core.
