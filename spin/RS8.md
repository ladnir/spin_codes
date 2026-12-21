# Turbo SPIN (RS8 packet code)

`Parameters::PacketRs8T64` (Turbo SPIN) is the library's only code: a
precomputed half-rate binary code with stable descriptor identifier 8. It is
optimized for transposed encoding of 128-bit records. The public interface is
`Code`, `Workspace`, and `PreparedEncoder`.

```cpp
spin::Code code({.message_size=1u<<18,
                 .parameters=spin::Parameters::PacketRs8T64,
                 .route_seed=17, .inner_seed=41});
auto work=code.make_workspace();
auto buffer=code.make_buffer();
// Populate buffer with 2K records before encoding.
code.transpose_inplace_bytes(buffer.bytes(),work);
```

Setup and allocation occur before encoding. The in-place call overwrites the
first K records and preserves the remaining K. Separate-buffer transpose is
also supported. Forward encoding supports 128/256/512-bit records.
`PreparedEncoder` supports `Full` and `BankedHeuristic` setup; banked setup
reuses one exact plan under a structured, correlated refresh that the
certificate does not cover.

## Construction and sizing

Each group maps 128 input bits to 256 output bits using eight RS[8,4] rows
over GF(16). Eight independently randomized 32-bit columns connect this outer
to the four-bit packet route. The reverse column maps are multiplication by
nonzero GF(2^32) elements; forward encoding applies their binary adjoints.

The outer, routing structure and inner are shared across sizes: the inner is
the exact s22 map at every K (until 2026-11-11, K <= 65,536 used paired-s15,
which was only numerically certified at K16; seeded maps at those sizes changed).
The identifier therefore determines the inner without another caller option. `route_seed` determines the route and outer maps in separate
sampling domains; `inner_seed` determines the inner updates.

Accepted message sizes are positive multiples of 128 up to 132,152,832.
Call `valid_message_size` before allocating. `tile_rows` accepts 0 or 8.
Owned buffers use the existing automatic large-page policy.

## Backends

Implementations of the same seeded map are selected at runtime:

| Backend | Runs on | Kernels |
|---|---|---|
| `Avx512` | x86-64 with AVX-512F/VL/BW/DQ, VBMI, GFNI | Tuned transpose, forward, and setup |
| `Avx2Gfni` | x86-64 with AVX2 and GFNI (e.g. Intel 12th gen and later) | AVX2 kernels with GFNI byte maps, bit transposes and GL22 updates (every width); AVX2 setup |
| `Avx2` | x86-64 with AVX2 (no GFNI or AVX-512 needed) | Tuned transpose, forward, and setup |
| `Neon` | AArch64 (NEON; EOR3 when built with the SHA3 extension) | Tuned transpose and forward; portable setup |
| `Portable` | Any 64-bit CPU (plain C++) | Optimized transpose, forward, and setup |
| `Reference` | Any 64-bit CPU | Literal oracle, for checking |

`Automatic` picks the first available of `Avx512`, `Avx2Gfni`, `Avx2`, `Neon`,
`Portable`. Selecting `Avx2`, `Avx2Gfni` or `Portable` explicitly also uses
that tier's setup, so it measures that machine class on any CPU. Every setup
path produces bit-identical tables (`spin_turbo_setup_test`), and
`spin_rs8_test avx2|gfni|portable|neon` checks each kernel against the oracle
(CTests `spin_rs8_avx2`, `spin_rs8_gfni`, `spin_rs8_portable`,
`spin_rs8_neon`; each skips where its ISA is absent).

The library builds on any 64-bit target. Off x86-64 it uses NEON on AArch64
and the portable kernel elsewhere. AArch64 is checked by cross-compiling and
running the tests under QEMU; `tools/arm_check.sh` builds, tests and times the
NEON and portable tiers on a native AArch64 machine.

The AVX2 kernels keep the AVX-512 circuit: the s22 step is the same XOR
network in the fast basis, the per-epoch GL22 update uses four-Russians
tables instead of GFNI affine blocks, and the outer works on byte planes
obtained by an 8x8 register bit transpose, with GF(256) and nibble maps as
pshufb lookups instead of GFNI products. `Avx2Gfni` restores the GFNI
products and does the GL22 update as nine 8x8 affine blocks on byte planes.

Every backend supports 128/256/512-bit forward encoding, including
`Portable` and `Neon`. `capabilities()` reports which optimized x86 kernels
(`avx2`, `avx2gfni`, `avx512`) this CPU and build can run.

Peach (Ryzen 7950X, core 15, GCC 15.2, `SPIN_TUNE=generic`), 2026-11-12,
medians, AVX2 / AVX-512 on the same machine (`spin_turbo_backends_bench`,
`spin_setup_once_bench`; forward with streaming stores):

| K | Transpose | Forward 128-bit | Exact setup | Exact single use | Banked single use |
|---|---:|---:|---:|---:|---:|
| 2^16 | 0.40 / 0.11 ms | 0.40 / 0.13 ms | 0.50 / 0.42 ms | 0.90 / 0.54 ms | 0.43 / 0.14 ms |
| 2^18 | 1.63 / 0.46 ms | 1.64 / 0.54 ms | 2.02 / 1.69 ms | 3.80 / 2.24 ms | 1.74 / 0.60 ms |
| 2^20 | 7.98 / 3.02 ms | 9.59 / 4.27 ms | 9.76 / 8.38 ms | 20.3 / 11.9 ms | 9.74 / 3.97 ms |

The original `Avx2Gfni` kernels on the same machine and settings (forward
with streaming stores), before the paired 128-bit optimization:

| K | Transpose | Forward 128-bit | Forward 256-bit | Forward 512-bit | Exact single use |
|---|---:|---:|---:|---:|---:|
| 2^16 | 0.27 ms | 0.28 ms | 0.46 ms | 1.03 ms | 0.79 ms |
| 2^18 | 1.12 ms | 1.15 ms | 1.88 ms | 8.66 ms | 3.27 ms |
| 2^20 | 5.81 ms | 7.07 ms | 18.2 ms | 47.9 ms | 18.8 ms |

For scale, on an AVX2-only laptop (i7-13700H, WSL, unpinned) the SSE2 oracle
took about 35 ms for the 2^16 transpose and the scalar setup about 15 ms.

## AVX2 + GFNI

For 128-bit records, the generated inner loop evaluates two adjacent records
per YMM register and writes a 64-byte packet at a time. Forward and transpose
share the same epoch. Both generators use the operation schedule in
`tools/avx2_schedule.py` and carry twelve packed byte planes between epochs.
Assembly folds stack operands into GFNI and XOR instructions. Clang uses
explicit aligned spills at the same points to avoid misaligned stack traffic.
GCC assigns its own spill slots. Three optimization passes are disabled
locally in the GCC inner loop to preserve the XOR trees and prefetch spacing.

The outer pass processes one group at a time.
Above K = 262144, disjoint streaming forward calls with 64-byte-aligned
output route packets directly into the codeword, then evaluate in place.
The scatter spreads input prefetches across all eight symbols.
For K up to 262144, the generic transpose inner loop prefetches the 16 scattered
scratch lines it will write in the next epoch. At the end of the reverse
traversal it reuses the current route. Above that size, transpose prefetches
sequential input, streams scratch packets and prefetches six symbols ahead
when reading them back. With `SPIN_TUNE=znver4`, cached transpose prefetches
sequential input ten epochs ahead. Streaming transpose uses eight epochs
in generated C++ and ten in the assembly reference. Wide forward records
use the existing lane-parallel code.

To isolate this backend on Linux, start with a fresh build directory and
the compiler's standard target ISA. Run the benchmark on one idle core
with no other benchmarks running.

```sh
cmake -S spin -B out/gfni -DCMAKE_BUILD_TYPE=Release -DSPIN_ENABLE_AVX512=OFF \
  -DSPIN_GENERATED_GFNI=ON -DSPIN_BUILD_BENCHMARKS=ON
cmake --build out/gfni -j4
python3 spin/tools/check_avx2_codegen.py out/gfni/libspin.a out/gfni/spin_turbo_backends_bench
ctest --test-dir out/gfni -R spin_rs8_gfni --output-on-failure
out/gfni/spin_turbo_backends_bench gfni 1048576 13
```

The GNU objdump check requires VEX-encoded 256-bit GFNI and rejects EVEX
instructions, including 128- and 256-bit forms. It checks the supplied
objects, excluding dynamically linked libraries. Use `SPIN_GENERATED_GFNI=OFF`
for the original GFNI backend. The default generated path uses C++
intrinsics. To benchmark the assembly reference, repeat the build in a
separate directory with `-DSPIN_GFNI_ASM=ON`. The benchmark reports
streaming forward as `forward128s_ms`.

### Cached transpose on Intel

On a Core i7-13700H at K = 2^16, prefetching the scattered destinations
reduced whole-transpose latency by 16.8% for MSVC 19.52 on Windows and
18.9% for Clang 18 on WSL2 in generated C++. The same change reduced
assembly latency by 8.3% and 9.9%, respectively. Both comparisons used
the same plan and buffers, with 36 alternating pairs per run and three
runs. Percentages are medians of the per-run median latency changes.

### Shared schedule on GCC and Clang

On Peach (Ryzen 9 7950X, core 15), prefetching the next epoch's scatter
destinations increased generated C++ transpose time by a median 3.24%
and assembly time by 2.47% across six compilers and six cached sizes
(2^12 and 2^14 through 2^18). Each run used 36 alternating pairs.
The Zen 4 tuning therefore keeps the sequential input prefetch for cached
transpose. At 2^24, the median streaming transpose gap to assembly was 5.33%
with ten epochs of C++ lookahead. With eight epochs in the tuned build,
the gap was 2.28%.

The table gives whole-call medians in milliseconds at K = 2^20 with
`SPIN_TUNE=znver4` and AVX-512 disabled. Each compiler built both paths.
They share aligned, repeated buffers with streaming forward and separate
transpose output. Each entry is the median of three run medians with 48
alternating pairs per run. Setup and warm-up calls are excluded.

| Compiler | Forward ASM | Forward C++ | Transpose ASM | Transpose C++ |
|---|---:|---:|---:|---:|
| GCC 13 | 3.074 | 3.104 | 3.128 | 3.182 |
| GCC 14 | 3.094 | 3.142 | 3.142 | 3.201 |
| GCC 15 | 3.099 | 3.169 | 3.109 | 3.157 |
| Clang 18 | 3.056 | 3.129 | 3.155 | 3.172 |
| Clang 19 | 3.208 | 3.270 | 3.200 | 3.219 |
| Clang 21 | 3.250 | 3.348 | 3.167 | 3.239 |

Across powers of two from 2^7 through 2^24, the median C++ latency
premium was 1.51% forward and 1.54% transpose. Each comparison uses the median
of three runs of 8 to 48 pairs, taking the median paired time ratio in
each run. Of 216 compiler, size and direction combinations,
196 were within 3% of assembly. The largest C++ slowdown was
4.57% for Clang 19 transpose at 2^18.

### Earlier implementations

The following measurements predate the shared schedule. The comparison of
the original and earlier paired C++ kernels uses Peach, GCC 15.2,
`SPIN_TUNE=znver4`, and AVX-512 disabled. Each value is the median of
three runs of 13 samples with repeated, aligned buffers, two warm-ups,
streaming forward and separate transpose output. Setup is excluded.

| K | Original forward | Paired forward | Original transpose | Paired transpose |
|---|---:|---:|---:|---:|
| 2^16 | 0.289 ms | 0.200 ms | 0.280 ms | 0.196 ms |
| 2^18 | 1.170 ms | 0.811 ms | 1.136 ms | 0.787 ms |
| 2^20 | 7.182 ms | 3.377 ms | 6.618 ms | 3.482 ms |
| 2^22 | 41.083 ms | 14.351 ms | 34.029 ms | 17.109 ms |
| 2^24 | 176.401 ms | 64.316 ms | 139.597 ms | 72.426 ms |

With the same machine, compiler and buffer policy, five alternating runs
of 51 samples at K = 2^20 gave the following medians of run medians.
The last two rows use identical outer prefetch policies. Only the inner
implementation changes between them.

| 128-bit path | Forward | Transpose |
|---|---:|---:|
| Paired C++ before prefetch tuning | 3.326 ms | 3.448 ms |
| Paired C++ with staggered prefetch | 3.260 ms | 3.346 ms |
| Generated assembly with staggered prefetch | 3.088 ms | 3.112 ms |

In a separate sweep of powers of two from 2^7 to 2^24 (three runs of
13 samples each), assembly with staggered prefetch improved both directions
at every size over the earlier paired C++ path. Forward and transpose
took 3.144 and 3.168 ms at 2^20, and 51.575 and 66.217 ms at 2^24.
These timings use a Zen 4 processor with the AVX-512 backend disabled.

## Generated kernel schedules

The [build settings](README.md#choosing-a-kernel) select the generated
128-bit kernels. Assembly and C++ intrinsics share the outer schedule.
The C++ compiler controls register allocation and final instruction order.
The Windows x64 assembly uses the same loop schedules as Linux. It saves
the low 128 bits of XMM6–XMM15 and the nonvolatile integer registers it
uses, then maps arguments to the loop registers once per call.
On Linux with Clang before 21, SPIN uses the system assembler for AVX-512
because Clang 18 and 19 misencoded some GFNI displacements in testing.

For transpose, `SPIN_GENERATED_INNER` enables a reverse traversal above K = 262144.
Each epoch reads 16 packets and scatters 1 KiB to scratch. On Zen 4 the
kernel prefetches cached destinations into L2. Through K = 786432 it
caches 12 packets per epoch. Through K = 2097152 it caches all packets
in the first 22 MiB of the reverse traversal, then streams the rest.
Larger inputs stream every packet and prefetch input lines in descending
address order, five epochs ahead with T0 and 32 ahead with T1.
In the split assembly kernel, inputs through 40 MiB use an early store
in the cached phase.
This early-store loop prefetches route and coefficient lines with NTA
20 and 16 epochs ahead, respectively. The route lookup for destination
prefetches runs 16 epochs ahead. In-place calls retain the input suffix.

With `SPIN_GENERATED_OUTER` enabled, transpose uses a generated outer loop
with cached stores through K = 196608. This loop accepts unaligned output
and omits software prefetches. For 196608 < K <= 1572864, 64-byte aligned
output uses the generated streaming loop. It prefetches scratch twelve
groups ahead with T2 and fifteen columns ahead with T0 (eight columns per
group). Both assembly loops keep two columns in registers while finishing
each pair of planes. The other six occupy 3 KiB of aligned stack storage.
All other cases use the existing C++ outer pass.

For forward with both switches enabled, aligned, disjoint 128-bit streaming calls select
a scatter schedule per message. The Zen 4 schedule caches 32, 10, 4, or 0
of 32 output pairs per group as K crosses 262144, 1572864, and 3145728.
For 3145728 < K <= 4194304, consecutive Streaming calls on the same
workspace and destination address keep 4 pairs per group cached for the
first 2097152 inputs, then stream all pairs. The workspace uses the address
as a reuse hint. Use Fresh if other work has evicted the buffer.
Above K = 1572864 the generated inner loop keeps its near packet and
coefficient prefetches and drops the second packet prefetch 36 epochs ahead.
For Fresh calls with both generated stages, a 64-byte aligned destination,
128-bit records and K up to 262144, the cached scatter writes into the
existing workspace. The inner kernel reads those packets consecutively.
It prefetches the first two destination lines two epochs ahead for cached
stores and streams the remaining 14 lines per epoch. One fence completes
the writes before return. This avoids a separate copy into a cold matrix.
The small scatter adds a table of K/2 32-bit offsets (2K bytes) to the
AVX-512 plan for K up to 262144. Cached calls, wider records, and output
buffers lacking 64-byte alignment use the existing staged path. Measure
the full consumer workload before retuning the cutoffs for another CPU.

## Certificate scope

The completed bounds below give 10% relative distance under the corresponding
random-setup model. Margin lambda bounds the probability of sampling a bad
code by 2^(-lambda). The implementation preserves the checked research maps
and setup domains. Accepting another natural size does not certify it.

| Message size | Inner | Distance lower bound | Margin (bits) |
|---|---|---:|---:|
| 2^14 | Exact s22 | 3,277 | 64.25152 |
| 2^16 | Exact s22 | 13,108 | 62.34042 |
| 2^18 | Exact s22 | 52,429 | 60.36266 |
| 2^20 | Exact s22 | 209,716 | 58.36785 |
| 2^22 | Exact s22 | 838,861 | 56.3691 |
| 2^24 | Exact s22 | 3,355,444 | 54.36978 |
| 2^26 | Exact s22 | 13,421,773 | 52.32161 |

Every margin is a Lean theorem (`Spin.Turbo.G{e}Final.g{e}_endpoint` in
`research/lean`; regeneration inputs in `research/lean/ladder_plans/`), using
only Lean's standard axioms.

These margins are Turbo's own: they account for the RS8 outer and do not
inherit the larger margin of the retired RS16 s22 profile.

## Validation

The 2026-10-03 promotion comparison measured these precomputed, single-threaded
128-bit in-place transpose times through the public API:

| K | Public API | Frozen research | Public/research difference |
|---|---:|---:|---:|
| 2^16 | 0.099526 ms | 0.099050 ms | +0.48% |
| 2^18 | 0.461416 ms | 0.460890 ms | +0.11% |
| 2^20 | 2.861814 ms | 2.869859 ms | -0.28% |

Each entry is the median of eight process medians: four seeds, each tested in
both comparison orders. K16/K18/K20 used 2001/1001/301 timed calls per process,
after five warmups. Setup, allocation, and input filling were excluded; inputs
were not reset between calls. The machine was a Ryzen 7950X, pinned to core 15,
with GCC 15.2 and `SPIN_TUNE=znver4`. All benchmarks ran serially.

K16 used normal memory. K18 and K20 explicitly requested `PreferHugePages`
for data and scratch, matching the research campaign. These are memory-policy
settings, not a guarantee that the operating system supplies huge pages.
The default `Automatic` policy requests them only for allocations of at least
16 MiB; callers reproducing the K18 timing should request them explicitly.
All matched checksums agree. No process was excluded; one K18 public process
had a 0.486107 ms median, versus 0.460119--0.461882 ms for the other seven.
The small aggregate differences show no material promotion regression.

`spin_rs8_test` exercises public API behavior, portable/optimized agreement,
natural-size boundaries, forward adjoints at all widths, in-place suffix
preservation, workspace reuse, and both prepared modes.
`SPIN_BUILD_BENCHMARKS=ON` builds the timing drivers; consumers need neither.

The 2026-10-03 promotion also compared the public path byte-for-byte with the
frozen research implementation (an optional oracle test, removed in SPIN 0.4
with the research experiments; see commit `584a7fb6`). The fixed
forward/transpose known answers in `spin_rs8_test` carry that check forward.
