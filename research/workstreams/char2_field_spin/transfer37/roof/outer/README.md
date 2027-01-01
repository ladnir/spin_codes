# GF256 outer scheduling on Peach

**Use tune 17 for 2^20.** Standalone time was 2.827–2.829 ms across three confirmation seeds. A complete 32-plane sweep took 90.70–90.97 ms. The unchanged [inner schedule 16](../epoch/README.md) now costs more cycles than the outer. Keep its arithmetic and hint timing fixed for this comparison. The only change inside the scan is the byte stride between regions.

## What to run

The large-input candidate uses the two-wide p3 prefix, one four-group block at a time, both cosets back-to-back, streaming scratch stores, 38 extra cache lines per scratch row and streaming final output. The first coset's mixer issues eight consecutive prefetcht1 instructions at the top of each pair, then advances the hint pointer by 512 bytes. The second mixer is the original mixAsm. No change to the encoder map, setup distribution or distance argument is intended. These are research kernels only.

The extra SysV argument in r9 points to the input two blocks ahead (16 KiB). The assembly moves it to r11 before reusing r9 for the key bound. The C++ caller wraps within the plane, including the last two blocks. The tested row counts are powers of two. There is no next-plane or guard-page dependency. The prefix tile is the same explicit 8 KiB aligned stack allocation as before. There are no hot-loop indirect calls in the algorithm design. Each variant binds its hand assembly symbols at compile time.

For 2^20 inputs, each of the 256 scratch rows holds 8,192 records of 16 bytes. Set the row stride to 8,192 + 4 × 38 = 8,344 records, or 133,504 bytes. Allocate 32 MiB + 608 KiB. Compared with the original one-line pad this costs 592 KiB. Only the first padding line is initialized by the producer. All variants keep the same routes. Tune 4, the equivalent 62-line version, was essentially tied but needs another 384 KiB.

## Work and latency model

One block contains 512 input records (8 KiB). The two prefix transforms read that block twice, each filling the same 8 KiB temporary. Each mixer reads the tile and 1,152 packed key bytes, writing 128 full cache lines to separate scratch regions. Each of 16 pair iterations writes eight lines. Across a block the scratch output is 16 KiB. Sixteen scan epochs consume that much scratch and emit 16 KiB. There are 2,048 blocks in a 2^20 encode. The producer finishes and fences before the routed consumer starts. Within the producer the mixer overlaps advance input requests with current arithmetic and scratch writes.

* Tile 32 separates the two uses of one block by work on seven other blocks. Tile 4 consumes both cosets immediately. This reduces the intervening distinct input footprint from roughly 64 KiB to 8 KiB. The first mixer issues 16 × 8 hints, covering all 128 lines of a future block. In the four-group schedule two blocks cost about 2 × 512 × 5.65 = 5,786 cycles. This is a start-to-start interval. Individual hints issue partway through the first block.
* The linked mixer pair retains 22 GF operations, 30 logic operations, 18 shuffles, 584 explicit load bytes, 512 store bytes and 81 vector destinations. Eight hints and a pointer increment bring 96 instructions to 105. Peak architectural ZMM liveness stays at 32. The linked assembly loop check found no stack references in the mixer, prefix or scan loops.
* Under the [prior issue model](../README.md), the 35-cycle vector term still dominates a pair. The added address and dispatch terms stay below 35. Eight prefix iterations of each type and 32 mixer pairs give 8 × (32 + 42) + 32 × 35 = 1,712 cycles if resource terms are charged separately per loop. Pooling the arithmetic across loops gives the earlier optimistic 1,672. At 5.65 cycles/input the measured producer takes about 2,894 cycles per block. The gap includes load latency, the scratch interface, calls, fences and other work. The issue model alone cannot predict it.
* At K = 2^20 the row stride in cache lines is 2048 + d. Consecutive row starts visit 64 / gcd(64,d) different line offsets within a 4 KiB page. This describes low address bits even with huge pages. It is a useful predictor of write-combining pressure. It does not establish a particular physical bank mapping.

## Scratch stores and the scan

Standalone seed 113, streaming stores, tile 32, original input schedule. WCB counts non-cacheable store commit cancellations when the buffer was full per input, not cycles. Stage cycles per input were measured separately.

| Pad lines | Distinct offsets | Outer | Inner | WCB | ms |
|---:|---:|---:|---:|---:|---:|
| 1 | 64 | 7.85 | 6.66 | 0.004 | 3.502 |
| 2 | 32 | 7.69 | 6.63 | 0.004 | 3.374 |
| 4 | 16 | 8.53 | 6.68 | 0.105 | 3.592 |
| 8 | 8 | 12.84 | 6.62 | 0.231 | 4.577 |
| 16 | 4 | 18.90 | 6.59 | 0.106 | 6.022 |
| 62 | 32 | 7.69 | 6.48 | 0.005 | 3.330 |
| 64 | 1 | 18.29 | 6.45 | 0.806 | 5.786 |

The WCB count alone is insufficient to rank layouts. A 16-line pad has fewer cancellations than an eight-line pad yet takes longer. Scanning alone would favor some of the worst producer strides. The first screen also tried staging two, four or eight prefix tiles and issuing adjacent lines of each eight-region group before advancing. With a 129-vector temporary pitch, times were 3.507, 3.815 and 4.120 ms. The larger stack working set and altered schedule are part of those costs. Cached stores to both cosets at this size took 4.509 ms with tile 4. Caching just one coset also lost.

The issue sweep varied the order of the eight stores, moved stores directly behind their final ternary XOR, unrolled two and four pairs, and tried partial input and key prefetch. Store-only variants at pad 62 stayed near 3.30–3.31 ms. The useful change was issuing all eight input hints together. The lead sweep then exposed a large interaction with the time between cosets.

## Confirmation with a fixed scan

Seed 271 standalone 2^20. All eight combinations of three changes are in one executable. Use within-build comparisons. The previous control is ID 0. The two-block lookahead uses only the first coset mixer.

| Pad | Tile | No input hints, ms | Input hints, ms |
|---:|---:|---:|---:|
| 1 | 32 | 3.425 | 3.044 |
| 1 | 4 | 3.403 | 2.892 |
| 62 | 32 | 3.321 | 2.993 |
| 62 | 4 | 3.328 | 2.828 |

At pad 62 reducing the tile cost 0.007 ms without hints and saved 0.165 ms with hints. A screen of one change at a time would miss that interaction. The more compact pad 38 version ran in 2.828 ms. At the original one-line pad, tune 9 still beats 3 ms without changing scratch space.

On seed 271 the outer went from 7.89 to 5.65 cycles/input in the register-stall runs. FP register dispatch stall cycles fell from 2.19 to 1.27 and FP scheduler stall cycles from 3.23 to 1.40. The separate store-cancellation runs put the routed scan at 7.08 versus 6.43. Dispatch events overlap. The outer near-DRAM demand-fill event fell from 0.1016 to 0.0028 per input. Early requests can move traffic between hardware events. These measurements do not imply a corresponding reduction in total memory traffic. The change increased total instructions per input from 21.01 to 21.29. Full time fell despite that increase.

| Seed | Standalone control / 17 ms | Cycles per input for 17 | 32 fresh control / 17 ms |
|---|---:|---:|---:|
| 271 | 3.425 / 2.828 | 12.071 | 112.532 / 90.819 |
| 577 | 3.479 / 2.829 | 12.078 | 113.183 / 90.975 |
| 1297 | 3.431 / 2.827 | 12.067 | 112.884 / 90.696 |

At nominal 4.5 GHz the target is 12.875 cycles/input. Even the worst of the 18 standalone pass medians for ID 17 was below 2.833 ms. Trials across seeds use the same synthetic payload with different encoder plans. This establishes performance on this machine and workload only.

## Fresh PCS planes with cached scratch

Use tune 30 for 2^17 and 2^18. It keeps the original one-line padding, four-group tile and cached scratch, adding the two-block input hint stream to the first mixer. Its control is tune 29. Final output stores stay non-temporal. Each complete sweep visits disjoint inputs totaling 512 MiB and outputs totaling 1 GiB, with scratch reused between planes.

| Fresh sweep | Seed | Control ms | Prefetched ms |
|---|---:|---:|---:|
| 256 × 2^17 | 271 | 99.924 | 77.533 |
| 256 × 2^17 | 577 | 99.759 | 77.553 |
| 128 × 2^18 | 271 | 99.087 | 76.630 |
| 128 × 2^18 | 577 | 99.486 | 77.245 |

In the separate single-plane counter run on seed 271 at 2^18, producer cost fell from 9.010 to 5.144 cycles/input. The scan measured 5.295 cycles/input in both cases. The large streaming schedule took 97.06 ms on the corresponding fresh sweep. The two scratch policies serve different sizes. We have not timed the crossover at 2^19.

## Measurement and reproduction

All runs were serial on Peach CPU 2 (Ryzen 9 7950X, nominal 4.5 GHz, boost disabled, GCC 15.2). Seed 113 was used to explore schedules. The final timing runs use 271, 577 and 1297 for large planes, 271 and 577 for smaller planes. Reported values are medians of pass medians, reversing and rotating the variant order. Each variant had three warmups per pass. Standalone confirmation used six passes of 43 calls. Fresh used four passes of five sweeps. Timers exclude allocation, input generation, setup, reference and output hashing. Standalone input is regenerated with streaming stores outside each timed call. Fresh data is generated once and the same disjoint sweep is repeated. No PCS hashing is included.

Groups of per-thread user counters run separately with multiplexing rejected. Large confirmation stage counters used three passes of 17 encodes, cached counters three of 31. The fields in result.txt use group 1 for large phase cycles and group 4 for cached phase cycles. Elapsed time and total cycles come from group 2 without intermediate reads. Do not add stage measurements from different runs to predict total time. See [counter definitions](../counters.h) and the archived tune/events.txt. The same-build control uses the prior algorithm with the current benchmark wrapper. It is not a byte-identical historical executable.

* [outer.h](outer.h) binds fixed-width producer schedules. [design.py](design.py) emits the assembly, scan strides, benchmark and per-variant scratch extent checks. [schedule_outer.py](schedule_outer.py) defines the store ordering, hints and tuning matrix.
* [model.py](model.py) measures linked assembly including folded operands. [report.py](report.py) checks output digests across builds. All 494 dense reference checks with scratch guard pages passed, including repeated controls. There were 58,948 timing rows including stage samples and 25 digest groups. These are sampled functional checks.
* From the repository root on a quiet compatible host run [repeat.sh](repeat.sh). The combined driver was syntax checked. We ran its constituent suites separately. Earlier screens predated the extra prefetch parameter, so use the per-phase archive snapshots for the exact original builds. Layout IDs are decimal in layout.txt and base 36 in the input matrices. Each build has its own IDs.
* The off-host evidence record and restore notes are in `C:/Users/peter/.codex/artifacts/permute_conv/outer37-peach-J9rXCXLB`. Archive SHA-256 `8ef81bba8f5883c7e39575b9c710a6595e10f68a0ecf530bc97ba357b0e79a7c`. All 501 entries and the 99 pinned source hashes were checked before reclaiming remote scratch.

Next measure the 2^19 crossover and compare the two selected kernels under the real PCS input producer and output consumer. That will determine whether the current prefetch lead survives end-to-end cache pressure.
