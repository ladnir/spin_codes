# Matching application and standalone encoding rates on Peach

This is a follow-up to the [alignment and staging experiment](README.md). [Per-process timings and checksums](../../data/turbo_phase_controls_20261221.json) use CPU 15 at a requested 4.5 GHz, boost off. All runs were serial. The SPIN sources and both static libraries are unchanged. Each comparison uses the library linked by that application.

## PCS

The matched standalone test uses the same seed pair, 128-bit records, compiler and SPIN archive as the Hypercat build. Each pass encodes 512 MiB into 1 GiB. The warm control reuses the same input and output addresses. The other controls advance the input through the matrix, so this comparison includes the cost of reading a new input for every plane.

| Encoding workload, ms | Square, 512 × 2¹⁶ | Longer rows, 128 × 2¹⁸ |
| --- | ---: | ---: |
| Warm standalone | 53.91 | 56.39 |
| New input per plane, warm output | 54.50 | 56.86 |
| Staging copy alone | 37.50 | 37.56 |
| PCS with staging | 92.65 | 93.77 |
| PCS with separate outer and inner stages | 68.95 | 69.08 |
| PCS with the permutation applied in the outer stage | **66.14** | **68.04** |
| Fraction of warm throughput | **81.5%** | **82.9%** |
| Commitment and opening, staged → final | 296.69 → 269.89 | 297.60 → 270.70 |

The copy accounted for most of the staging gap. The new adapter scatters packets into reusable scratch with the library's generated cached scatter. The outer stage applies the permutation once, so the inner stage reads successive packets and streams final outputs directly into the retained matrix. Opening keeps the original plan. The warm kernel can update its output in place. Even after eliminating the copy, writing the full matrix costs an additional 12.23 and 11.66 ms relative to the warm benchmark. These measurements do not separate memory cost from the change of inner kernel.

The adapter keeps a second, forward-only plan and scratch. Reported workspace grew from 4,227,072 to 5,476,352 bytes for square and from 16,908,288 to 21,905,408 bytes for longer rows. This experimental path depends on internal symbols at the pinned revision and supports only the two measured one-lane dimensions. It is off by default.

The [matrix benchmark](matrix.cpp) checks complete output bytes against the public API before six timed passes in alternating order. The copy experiment times encoding and copying separately within the same pass. PCS values are medians of 14 trials per cell. Across all three application policies, 84 proofs verified with matching checksums and proof lengths. The 34 selected library tests passed, including full-plane equality for two seed pairs at four destination offsets.

## Silent OT

The sender streams complete PPRF leaves to the expansion vector once the vector reaches 32 MiB. Streaming is opt-in for the SPIN sender on the AVX-512 and VAES path. Smaller buffers, unaligned destinations and the receiver retain cached stores. The receiver still packs choice bits before transpose. Regular OT reuses the prepared map. Stationary OT refreshes the map every batch.

| 2²⁰ sender, ms | Standalone | Previous integration | New integration | Full batch, previous → new |
| --- | ---: | ---: | ---: | ---: |
| Regular compression | 2.113 | 2.529 | **2.037** | 6.232 → 5.432 |
| Stationary compression with refresh | 3.131 | 3.992 | **3.138** | 7.192 → 6.077 |

The standalone control uses the same prepared encoder and expansion buffer as the instrumented sender. The regular row times repeated in-place transposes. Stationary uses the same sequential refresh schedule as the application. Repeating a single stationary map took 2.089 ms. That omits both refresh and its effects on the cache. The final stationary build prefetches eight 128-bit blocks ahead during leaf generation. It was sensitive to instruction scheduling. A 24-block prefetch in the full executable produced 7.082 ms per batch, despite faster pilot measurements.

| Paired runs, 2²⁰ | Sender compression | Receiver compression including choice packing | Sender batch | Receiver batch |
| --- | ---: | ---: | ---: | ---: |
| Regular | 3.897 | 4.752 | 7.316 | 8.327 |
| Stationary | 4.559 | 5.404 | 7.505 | 8.647 |

Times are ms per party while both parties' state is resident. The sender and receiver execute sequentially on one core with buffered transport. The paired regular sender improved from 7.650 ms, while the receiver moved from 8.303 to 8.327 ms. Paired compression still trails standalone. At 2¹⁸ the streaming leaf path stays off. The regular single-sender total moved from 1.294 to 1.305 ms and stationary from 1.291 to 1.289 ms. The 16 selected PPRF and Silent OT tests passed. All four fixed-seed digests matched, as did the initial hashed OTs in every process and every timed paired batch.

## Reproduction

1. Start with the [previous consumer patches](README.md#reproduction) and the same frozen SPIN checkout. Apply [pcs_split.patch](pcs_split.patch) at the Hypercat root and [libote_stream.patch](libote_stream.patch) at the libOTe root. Rebuild libOTe and all consumers of the modified headers.
2. Build the PCS benchmark with `HYPERCAT_SPIN_SOURCE` pointing at the frozen source, `HYPERCAT_SPIN_SPLIT=1`, the generated AVX-512 scatter enabled, and the earlier compiler flags. Run the [same benchmark commands](rerun_consumers.sh) with `--output-stores split` at one lane. Compare against the staged policy. Run the command for each shape twice with seven samples, reversing shape order on the second pass.
3. Compile [matrix.cpp](matrix.cpp) and [identity.cpp](identity.cpp) separately with Clang 21, `-std=c++20 -O3 -DNDEBUG -march=znver4`, the SPIN `include` and `src` directories on the include path, and the exact SPIN archive from the PCS build. Run each executable with 65536 and 262144 as separate single arguments. Use the locks and CPU affinity from the replay script for every run. Discard pass zero, which checks outputs.
4. The OT control is the earlier alignment and page-hint build. Compare it with the streamed build using the OT section of the replay script. Both use streaming hash output. The full-frontend measurements use three process medians of 101 timed batches, with five warmups per process and reversed executable order in the second pass. The profiler uses a separate executable and adds isolated transposes after the timed OT batches. The measured application totals include expansion, compression and hashing.
