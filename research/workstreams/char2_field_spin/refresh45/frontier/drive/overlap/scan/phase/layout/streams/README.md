# Batching the 32-stream producer for the 43.8% encoder

[encode_batched](batch.h) measured **3.465 ms** against **3.523 ms** for [encode_rotated](../README.md) on Peach. Keep the 32 physical streams and the rotated 16-bit plan. Changing the scratch prefetch hint gave most of the gain. The 3.4 ms target remains open.

This is the same rate-half [map and distance claim](../../../../../../README.md#map-and-distance) under the same ideal setup assumptions. Benchmark seeds are fixtures. Both implementations share the plan, scan, output order, 16 MiB scratch buffer, 4 MiB packed index and 16 KiB FFT workspace.

## Full encoder

Peach Ryzen 7950X, CPU 2, single thread, 4.5 GHz cap, GCC 15.2 with -O3 -march=znver4. K = 2²⁰ records of 16 bytes. The timer covers both cosets, 32 MiB of output, carry and the final fence. Allocation, planning, input generation, correctness checks and PCS work are outside it.

| Trial | Order | Rotated ms | Batched ms | Batched p95 ms |
|---|---|---:|---:|---:|
| Five seeds | Repeated | 3.523 | 3.465 | 3.504 |
| Five seeds | Alternating | 3.522 | 3.466 | 3.505 |
| Fresh process | Repeated | 3.514 | 3.475 | 3.516 |
| Fresh process | Alternating | 3.518 | 3.472 | 3.516 |
| Five held-out seeds | Repeated | 3.502 | 3.455 | 3.506 |
| Five held-out seeds | Alternating | 3.505 | 3.453 | 3.509 |

[check.cpp](check.cpp) runs both orders with eight warmups and 32 measured calls per implementation, order, mode and seed. Times are medians of block medians. The p95 uses nearest rank over individual calls per row. None of 1,664 batched calls beat 3.4 ms. The longest took 3.736 ms.

Seeds were 113, 271, 577, 997, 1523, then 577, 271, 113, then 14503, 15727, 16741, 17783, 18913. Every seed passed the index check, guarded dense oracle with read-only input and setup arrays, and full comparisons against the parent. Inputs included random data, zero, singletons at the ends and around the midpoint, and two patterns probing opposite sides of every tile boundary. Timed calls check a final tag.

## Why preserve the streams

One tile emits 32 × 512 bytes per coset. The eight lines per stream are contiguous. Consecutive streams start 512 KiB apart, so equal offsets collide in a simple low-bit cache set model. A stream advances by 512 bytes after 16 KiB of aggregate output. A model based only on simultaneous write streams misses the scan cost.

The interleaved layouts pack G adjacent slab slices together. This reduces the stream count to 32/G and raises a region's line-group stride from 512 to 512G bytes. These experiments use 32-bit offsets, doubling the route table. G = 1 separates that implementation cost from grouping. Sweep s9 tried every power of two from 1 to 32. The three-seed s10 comparison below uses T1 with one tile of lead and reports instrumented medians per original input record.

| Layout | Streams | Producer cycles | Store queue event | Scan cycles | Total ms |
|---|---:|---:|---:|---:|---:|
| Packed 16-bit | 32 | 6.860 | 0.115 | 8.043 | 3.510 |
| Wide G = 1 | 32 | 6.878 | 0.113 | 8.212 | 3.548 |
| Wide G = 4 | 8 | 6.747 | 0.018 | 9.685 | 3.871 |
| Wide G = 32 | 1 | 6.902 | 0.032 | 11.341 | 4.283 |

Eight streams saved 0.131 producer cycles versus the wide control and lost 1.473 scan cycles. This rules out these interleavings for this scan. Other ways to reduce streams could behave differently. With the original layout, dropping write prefetches drove producer cycles from 6.987 to 9.548 in s1. Non-temporal stores without hints brought producer cycles back to 6.986 but pushed the immediately following scan from 8.017 to 12.090.

## What helped

[streams.py](streams.py) emits t1_b2_f12_batch from rotated.S. Replace PREFETCHW one tile ahead with PREFETCHT1 two tiles ahead, a 32 KiB aggregate lead. Space the eight hints in the wide terminal by 12 body instructions. The narrow interleaved section retains its hint positions. T1 requests a cache level and the CPU controls actual placement.

Loop over pairs of forward and reverse workspace orientations in assembly. Seven line offsets stay in integer registers across each constant rotation. Main calls per coset drop from 1,022 to eight, covering seven runs of 128 tiles and one of 126. The last two tiles use the original epilogue. Disassembly shows six integer saves and restores per batch, a stack argument load and a loop-bound comparison. No vector spills or nested calls were found.

| s20, three seeds in one executable | Producer cycles |
|---|---:|
| Parent | 6.973 |
| Batch alone | 6.936 |
| T1 alone | 6.781 |
| T1 two tiles ahead | 6.804 |
| Same plus hint spacing | 6.799 |
| Same plus batching | 6.722 |
| Diagnostic, stores collapsed onto hot lines without hints | 6.556 |
| Diagnostic, main stores and hints removed | 6.406 |

The extra lead and spacing have no clear independent win. The last two rows produce invalid scratch and keep the epilogue. They indicate scale only. Removing stores also changes scheduling and contention.

## Release counters and budget

[profile.cpp](profile.cpp) alternates both versions on three seeds with 11 measured iterations per seed and event group. It rejects multiplexing and checks a full output per group. Entries are event medians per original input across both cosets. Counters can overlap. The l2_fills label denotes fills **from** L2 (raw 0x144).

| Producer | Rotated | Batched |
|---|---:|---:|
| Cycles | 7.056 | 6.871 |
| Instructions | 13.715 | 13.631 |
| l2_fills | 2.388 | 1.976 |
| L1D_miss_L2 | 0.198 | 0.035 |
| loadq | 0.100 | 0.032 |
| storeq | 0.153 | 0.176 |
| fpreg | 0.988 | 0.948 |
| fpsched | 3.107 | 3.058 |
| dram_demand | 0.001 | 0.001 |

The scan went from 8.041 to 8.047 cycles. The producer saw 17% fewer fills from L2, while store queue stalls actually rose in this build. The counters support reduced cache traffic more strongly than a consistent reduction in store stalls.

[place.sh](place.sh) tested seed 113 in ABBA order with 16 matched pairs of function entry offsets for both sides, 48 readings per phase and placement. This controls linked entry offsets, with no guarantee about absolute runtime addresses or internal instruction placement. Producer medians improved at all 16 positions, from 6.930–7.077 to 6.680–6.713 cycles. Scan medians rose slightly at all 16, from 8.008–8.025 to 8.036–8.053. These instrumented runs and the sweeps are separate builds from the full timings.

At 4.5 GHz, 3.4 ms allows 14.59 cycles per input. Holding the scan at 8.05 leaves at most 6.54 for the producer, roughly the hot-line diagnostic. The observed wall-time gap is about 0.28 cycles per input. Counter and timing runs differ, so the medians need not add exactly. Next, target the scan dependency chain and test whether diagonal key expansion can overlap the insert chains. Recheck the combined encoder.

## Replay

The off-host evidence directory is `C:/Users/peter/.codex/artifacts/permute_conv/streams438-peach-u00sppNd`. It contains sources, host and build records, sweep snapshots, logs, disassembly checks, entry offsets, summaries and a SHA-256 manifest. Run `python -B verify.py <evidence-directory>` from this folder to check the hashes, regenerate assembly and includes in memory, and recompute release summaries. Regenerate objects and binaries on Peach. The remote scratch directory was removed.

Copy the evidence root's source files into a fresh empty build directory on Peach. Run sequentially under the existing benchmark guard.

~~~sh
bash setup.sh
python3 -B emit_layout.py release >rotated.S
g++-15 -c rotated.S
bash release.sh c1 t1_b2_f12_batch
bash repeat.sh
bash place.sh
python3 -B summary.py
bash sweep.sh control 14 634 "113 271 577" ref nost_nop hot_nop t1 t1_b2 t1_b2_f12 batch t1_b2_f12_batch
~~~

The standalone entry point uses [batch.h](batch.h) with the objects listed in [release.sh](release.sh). Generate output.S with `python3 -B streams.py release t1_b2_f12_batch`. Other labels are research variants. Use each sweep's own snapshot and args for historical replay. The initial s3 lead test missed a reverse-path wrap and s4 supersedes it. Initial wide-layout attempts s6–s8 failed correctness checks during route and stride development. Discard all their timing rows. Corrected wide tests start at s9. Diagnostic hot, tight, nost, hotkey and hotin variants are excluded from encoder comparisons.
