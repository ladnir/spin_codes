# Banked transpose in stationary Silent OT

At 2²⁰ OTs the integrated kernel saves **1.15 ms per pair** on separate L3 caches. On one core an explicit streaming hint saves **1.55 ms**. A separate sender experiment saves 0.21 ms in isolation by generating PPRF leaves in tiles. The [paired follow-up](fusion/stream/README.md) measures how correction delivery affects both parties.

## Store policy

The [bank experiment](bank/README.md) traced much of the slowdown after refresh to changes in which scratch lines receive cached stores. The new kernel uses the permutation that refresh already generates. At 2²⁰ the mask selects the same 36 of 64 source regions on each refresh, even as their positions change. Each supplies 512 KiB of scattered stores. The reverse pass carries its six state registers across all boundaries. At other sizes it rounds each boundary down to a whole epoch, so a boundary epoch can touch both regions.

The default applies to generated AVX-512 banked block transposes from 2¹⁹ through 2²¹. It targets up to 18 MiB of cached stores below 40 MiB of input and streams all stores at 40 MiB and above. Use `setBankedScratchPolicy(spin::BankedScratchPolicy::Streaming)` on both encoders when the parties take turns on one core. The policy changes only scratch stores. Banked setup remains heuristic.

The [libOTe patch](libote_banked.patch) also moves the stationary expansion streaming threshold to 16 MiB and the separate receiver hash threshold to 2¹⁹ requests. Regular OT retains its thresholds. The comparisons below include both changes. At 2²⁰ both builds already streamed the expansion and receiver hash.

## Paired results

Combined time in ms sums the sender and receiver **within each sample**. Each party runs sequentially with both workspaces resident. The sender uses CPU 15. The receiver and verifier use either CPU 7 on another CCD or CPU 15. Expansion, code refresh, transpose and final hashing are timed. Setup, base correlations, transport, affinity changes and verification are outside the sum. The [data](../../data/turbo_banked_native_20261221.json) also report sums with verification included.

| OTs | Separate caches, previous → automatic | One core, previous → automatic | One core, explicit streaming |
| ---: | ---: | ---: | ---: |
| 262,144 | 2.836 → 2.821 | 3.826 → 3.860 | — |
| 524,288 | 6.217 → 5.220 | 7.687 → 6.059 | 5.865 |
| 786,432 | 10.991 → 8.187 | 12.028 → 9.540 | 9.019 |
| 1,048,576 | 12.053 → 10.908 | 13.491 → 13.050 | 11.941 |
| 1,048,704 | 12.700 → 12.094 | 14.141 → 13.601 | — |
| 1,310,720 | 16.302 → 14.975 | 17.643 → 15.829 | same policy |
| 2,097,152 | 26.992 → 25.267 | 27.987 → 26.063 | same policy |
| 4,194,304 | 53.571 → 53.332 | 53.137 → 53.281 | — |

At 2²⁰ on separate caches, sender and receiver transposes fell from 2.659 and 3.078 ms to 2.212 and 2.313 ms. Streaming both scratch buffers there cost 11.603 ms combined. On one core, streaming reduced transposes from 3.505 and 3.498 ms to 2.840 and 2.833 ms. Both placements still exceed the [earlier 2.040 ms regular sender-only reference](bank/README.md). The 128 extra requests just above 2²⁰ still cost 1.19 ms on separate caches. Both sizes use 312 trees, but tree length changes from 6,720 to 6,722 leaves. That breaks the whole-epoch boundary per tree assumed by the fusion prototype. The sweep does not isolate the cause of the slowdown.

### Measurement details

Peach ran a Ryzen 9 7950X at 4.5 GHz with boost off and GCC 15.2. These are instrumented paired runs with the assembly backend. Three passes rotated the process order. Each process discarded five warmups and measured 101 batches at 2²⁰, 15 at 2²¹ and larger, and 31 elsewhere. Tables use medians of process medians. All 4,410 measured batches verified with fresh codes and reused stationary leaf seeds.

Apply [alignment](cryptotools_alignment.patch) in cryptoTools, then the [expansion](libote_expansion.patch), [streaming](libote_stream.patch), [packing](libote_pack.patch), and [stationary](libote_stationary.patch) patches in the benchmark libOTe tree. For the integrated version add [banked](libote_banked.patch). Apply [paired probe](paired_probe.patch) to both and [scratch option](probe_scratch.patch) only to the integrated probe. Use `taskset -c 15` and `-nt -paired -rx CPU -k K -trials N`. Add `-streamScratch` for explicit streaming. The separately linked generated C++ and assembly versions matched the previous hashed OT digests at ten sizes for both policies.

Windows MSVC and WSL passed the x86 test suite on an Intel i7-13700H. The new Windows assembly compiled. Local execution exercised the existing AVX2 + GFNI path because this CPU lacks AVX-512. The Linux AVX-512 tests ran on Peach with both assembly and intrinsics. All four suites skipped NEON.

## Fusing leaf generation with the reverse pass

The [paired follow-up](fusion/stream/README.md) tests a forward leaf stream with both OT parties and measures the delay from sending corrections.

The [sender experiment](fusion/fusion.cpp) generates whole trees in reverse tile order, writes each correction to its original index, and passes six carry vectors to the next reverse segment. It handles 312 trees of 6,720 leaves and 512 zero padding blocks. A tile of 16 trees plus padding occupies 1.65 MiB. This avoids writing and rereading a complete 32 MiB intermediate. The harness retains full buffers for comparison and in-place output, so peak memory savings remain unmeasured.

| Sender stage, ms | Full vector | 16 trees | 24 trees | 32 trees |
| --- | ---: | ---: | ---: | ---: |
| Automatic | 4.168 | 3.955 | 3.960 | 3.994 |
| Streaming | 4.649 | 4.503 | 4.521 | 4.547 |

The stage includes stationary leaf generation from cached seeds, correction computation, banked refresh and transpose. It excludes transport, peer work and final OT hashing. The first untuned tiles lost to the full vector. The measured variant prefetches seed reads while keeping tile stores cached and removes redundant reverse input prefetches. The 16-tree automatic medians ranged from 3.928 to 4.180 ms, versus 3.950 to 3.973 ms for 24 trees.

The experiment uses the first integrated kernel revision at 2²⁰. Run [generate.py](fusion/generate.py) in an empty directory with the generated Linux `SpinReverseBanked.S` and patched `StationaryPprf.h` paths. Both the first and final kernels reproduce the same experimental files. Build the control from `fusion.cpp` and `chunk.S`, and the tuned variant from `ahead.cpp` and `resident.S`, using the benchmark frontend flags, SPIN assembly archive and `-Wl,--wrap=spin_reverse_banked`. On CPU 15 run the control with arguments `0 POLICY 0` and the tuned binary with `TREES POLICY 0`, using 0 for automatic and 1 for streaming. Alternate forward and reversed case order for five processes per case. Each checks all output blocks and all 312 corrections at three seeds, warms up five times and times 51 batches.

The next test should measure when the receiver gets its corrections. A fused sender may delay that message until the reverse pass is nearly complete. Keep the full expansion for any path that consumes the uncompressed vector, including debug and malicious checks. The experiment is single-threaded and uses synthetic inputs. It is outside the shipped kernel.

The verified off-host archive contains source snapshots, dependencies, both generations of kernels, compiler and link records, executables, scripts, raw samples and a SHA-256 manifest. Recreate machine-specific build directories and regenerate benchmark inputs from the harness seeds. The data file records the archive and manifest hashes.
