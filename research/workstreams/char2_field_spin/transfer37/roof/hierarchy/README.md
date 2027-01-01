# GF256 memory hierarchy on Peach

The unchanged [outer 17 and inner 16](../outer/README.md) took **2.825 and 2.833 ms** in isolated runs at 2^20. The 2.5 ms goal requires 10.729 cycles/input at nominal 4.5 GHz. The strongest evidence against relying on better cache residency alone is that the isolated stage replays with L2-sized sources still sum to 10.87 cycles/input, or 2.53 ms. This is a diagnostic estimate. It is neither a hard floor nor a realizable full encode.

## What was measured

One Ryzen 9 7950X core on Peach, logical CPU 2, boost off, nominal 4.5 GHz, GCC 15.2. The data cache sizes reported by Linux were 32 KiB L1D, 1 MiB private L2, and 32 MiB L3 shared by CPUs 0–7. The baseline executable rebuilt with the exact SHA-256 from the previous run. Standalone inputs are produced with non-temporal stores before timing. All comparisons are serial. Output stores are non-temporal. Hardware events are pinned nonmultiplexed per-thread user events, grouped with core cycles. Multiple groups require separate runs. Rates below use decimal GB/s. K counts 16-byte input records.

The unchanged executable's final standalone confirmation used six reordered pass medians of 61 calls for seed 271 and four for 577. The earlier mixed-size/policy sweep gave 2.903 ms at K = 2^20. Confirmation gave 2.825 ms for 271 and 2.833 ms for 577. The separately instrumented replay harness and interleaved copy comparisons ran slower. Use each control in its own harness. The interleaved measurements should temper any claim of a precise ceiling.

## Cache service rates

[stream.py](stream.py) emits fixed-width ZMM loops. [band.cpp](band.cpp) cycles over each working set and times the aggregate to amortize PMU reads. The read loop loads independent cache lines. The mixed loop issues independent reads and cached writes to disjoint halves. Its rate counts requested bytes in both directions, excluding allocation/writeback traffic. The read-only loop is used to normalize the load-side comparisons.

| Source tier | Read footprint | Read GB/s | Read B/cycle | Equal reads + writes GB/s |
|---|---:|---:|---:|---:|
| L1 | 16 KiB | 261.0 | 58.1 | 285.9 |
| L2 | 512 KiB | 143.6 | 32.0 | 140.5 |
| L3 | 16 MiB | 111.1 | 25.0 | 106.2 |
| Beyond L3 | 128 MiB | 54.1 | 12.1 | 32.7 |

The 128 MiB pure streaming store loop reached 57.0 GB/s. These are observed single-core rates, with no implication that independent peaks can be sustained simultaneously. A second test, [service.cpp](service.cpp), reuses the same sized read streams at each step while always writing a disjoint 32 MiB non-temporal destination. The outer ratio reads 20.5 MiB per 32 MiB written and the inner reads 37 MiB per 32 MiB. The separately timed stages produce the following results.

| Tier of read footprint | Outer footprint | Outer ms | Inner footprint | Inner ms |
|---|---:|---:|---:|---:|
| L1 | 10.25 KiB | 0.597 | 18.5 KiB | 0.589 |
| L2 | 164 KiB | 0.597 | 296 KiB | 0.635 |
| L3 | 5.125 MiB | 0.783 | 9.25 MiB | 0.865 |
| Full source | 20.5 MiB | 0.787 | 37 MiB | 1.255 |

These runs pre-warm the sources by repeating them. In particular 20.5 MiB fits L3. Adding the last row is not a cold full-pass bandwidth estimate.

### Relating the counters to the encoder

* **L1 load/store ports.** From the linked instruction count, outer memory operands are 70.375 read and 64 written bytes/input, including the explicit prefix tile, and inner operands are 83.5 read and 32 written. In L1 loops with similar ratios (70:64 and 84:32) the core handled 66.4 and 75.4 B/cycle. At 5.68 / 6.46 stage cycles per input, explicit operand rates are about 36% and 24% of those rates. The approximation favors wide contiguous loads and includes cached stores. The actual narrow gathers, address generation, prefetch and streaming stores make these a weak screen for port pressure.
* **L2 to L1.** The exact binary's 271 confirmation measured 0.364 and 1.723 local-L2 line fills per input for the outer and inner. Multiplying by 64 and dividing by the phase cycles gives 4.1 and 17.1 B/cycle, roughly 13% and 53% of the 32 B/cycle read test. The inner requests 32 useful scratch bytes, 4 route bytes and 1 refresh byte per input. Random 16-byte selections within a 128 KiB region lead to substantial repeated L1 fills. Hit traffic on other operands and prefetch also contribute.
* **L3.** In a warm 10.26 MiB outer source replay and 9.25 MiB scan replay, the useful rates are 20.5 / 5.131 and 37 / 6.048 B/cycle, about 16% and 24% of the L3 read test. This comparison applies only to the warm replay and counts distinct source bytes per traversal. The L3 hardware prefetch hit event saw 0.985 lines per line in the 16 MiB sequential read control. The core fill event credited 0.993 lines to L2. These events can describe different steps of the same transfer. They cannot be added to infer traffic.
* **Beyond L3.** No UMC or data-fabric byte counter was exposed under /sys/bus/event_source/devices. A named perf metric alone does not imply access. The 128 MiB read test counted only 0.165 DRAM-sourced core fills per line, with 0.903 L2 prefetch misses in both L2 and L3 per line. Software T1 hints also target L2 directly. A core-only DRAM percentage would be misleading. The comparisons below use useful traffic and elapsed time.

The calibration used raw events 0x44 masks 0x48/01/02 for data-cache fills sourced from DRAM or MMIO, local L2 and local CCX. Events 0x72/71 mask 0xff track L2 prefetch misses beyond L3 or hits in L3. Event 0x64 masks 0x08 and 0xf8 count L2 data misses and requests excluding L2 prefetch. Event 0x60 mask 0x04 counts direct L2 prefetch commands. See archived events.txt and [measure.h](measure.h). Counts converted to 64-byte equivalents for requests are not necessarily byte transfers. Stall counts can overlap.

## Does the traffic fit in 2.5 ms?

At 2^20 the useful traffic accounting is 16 MiB input + 4.5 MiB keys + 32 MiB scratch writes + 32 MiB scratch reads + 4 MiB route + 1 MiB refresh + 32 MiB final writes = 121.5 MiB. Input reuse across cosets is assumed, and tile traffic, padding and repeated fills are excluded. This is an accounting convention, not a measurement at a memory channel.

| Schedule | Time ms | Useful GB/s |
|---|---:|---:|
| Isolated encoder, seed 271 | 2.825 | 45.1 |
| Required | 2.500 | 51.0 |
| Independent sequential loads and constant stores, best in two runs | 2.273 / 2.328 | 56.0 / 54.7 |
| Sequential payload-dependent output, no software hints | 2.753 | 46.3 |
| Payload-dependent, two / three packet lookahead | 2.741 / 2.740 | 46.5 / 46.5 |

The earlier 46.2 GB/s service result was schedule-specific. The encoder reaches roughly 80–82% of the fastest independent streams. The goal requires 91–93%. A stronger control in [paired.py](paired.py) and [pipe.py](pipe.py) regenerates the 16 MiB input outside timing, separately reads the 4.5 MiB keys and 5 MiB auxiliary stream and uses the just-written scratch as the second input after a fence. It duplicates each 256-byte input packet and copies the resulting scratch to the final destination. Payload stores depend on data loads. The auxiliary reads are independent. All outputs were checked. These are still simplified streams without field arithmetic or scattered writes.

The full encoder compiled into those two controls ran in 3.083 / 3.024 ms alongside 2.753 / 2.740 ms copies. That is 89% / 91% of the corresponding copy rates in those harnesses. The isolated binary reached 97% of the best dependent-copy rate across runs. The cross-run figure is less reliable. The target exceeds that observed copy rate by 9.6%. At 46.5 GB/s, reducing the accounted volume by about 10.6 MiB would bridge that particular gap. This is a sensitivity calculation, not a necessary minimum saving. Memory concurrency and cache hits can change the service rate.

## Replaying the actual kernels

[replay.cpp](replay.cpp) repeats blocks while preserving the original 32 MiB scattered output for the outer. It repeats scan prefixes with the same region size, same inner assembly body, a shorter region count and fresh destination addresses within each timed pass. State starts over for each prefix. The scan includes its fence each time and the last prefetch wraps differently. Shorter inputs change boundary cost. The producer checks each block against the corresponding original output. The scan checks each prefix against the reference.

| Working set | Outer cycles/input | Working set | Inner cycles/input |
|---|---:|---|---:|
| 18.25 KiB | 5.125 | 148 KiB | 5.809 |
| 336 KiB | 5.116 | 592 KiB | 5.756 |
| 2.57 MiB | 5.114 | 2.31 MiB | 6.083 |
| 10.26 MiB | 5.131 | 9.25 MiB | 6.048 |
| 20.51 MiB | 5.121 | 18.5 MiB | 6.012 |
| | | 37 MiB | 6.577 |

The smallest possible full-size region needs 148 KiB with routing and refresh. To test actual L1 residency the smaller K = 2^17 kernel used one 18.5 KiB region and measured 5.884 cycles/input, including frequent resets and fences. At 296 KiB with that shorter region it measured 5.247. This keeps the workload distinction visible. There is no L1-only full 2^20 encoder.

### Locality experiment

[layout.cpp](layout.cpp) changes physical scratch positions off the clock and applies the inverse mapping to the indices so that the same 64 records are consumed in each epoch. The physical order is compacted within each window by sorting original positions. Every timed scan follows a sequential non-temporal refill, which differs from the real outer. Three reordered passes verified identical outputs. The rearrangement has no implementation cost included here.

| Window in records | Core fill B/input | Load queue stalls/input | Scan cycles/input |
|---:|---:|---:|---:|
| 8,192, original | 112.2 | 2.73 | 7.66 |
| 4,096 | 90.8 | 2.08 | 7.45 |
| 1,024 | 39.5 | 5.27 | 14.04 |
| 64 | 37.8 | 1.37 | 6.96 |
| 1, sequential | 37.9 | 0.73 | 6.79 |

Compaction can cut L1 fills while making the schedule worse. The 1,024-record window also raised FP register dispatch stalls from 2.23 to 5.37 cycles/input. The old hint burst still targets the next region. The experiment does not isolate which dependency is decisive. Sequential order saves 0.87 cycles/input in this diagnostic. It gives no reason to expect a free or equally large improvement with real scatter.

## Decision

The exact encoder's measured 12.05–12.08 cycles/input needs to drop by about 1.34 cycles/input for 2.5 ms. Holding the outer at 5.68 leaves 5.05 for the scan, below its L2 replay. Even an outer at 5.12 leaves 5.61. A reasonable experimental budget is 5.10 for the producer and 5.60 for the scan. Achieving that requires more than reproducing the cache-resident schedules at full scale. I would first test a joint sweep of next-region prefetch lead and routed-load issue distance with the current logical route and output order fixed. Time both stages and stop optimizing fill counts in isolation.

A separate practical result comes from the 512 MiB fresh input sweep with a 1 GiB retained destination. Each cell is the median of three pass medians of four sweeps. The streaming version is ID 17 with 38 lines of padding. Cached ID 30 uses one line. Both include input prefetch. These compare configurations, including their padding.

| Inputs/plane | Planes | Streaming ms | Cached ms |
|---|---:|---:|---:|
| 2^17 | 256 | 98.13 | 76.81 |
| 2^18 | 128 | 95.61 | 76.23 |
| 2^19 | 64 | 90.89 | 84.75 |
| 2^20 | 32 | 90.71 | 137.30 |

Use cached scratch through 2^19 on this host, then streaming at 2^20. At 2^19 the one-line streaming control took 95.04 ms and cached with 62 lines took 86.36 ms. This evaluates speed only and makes no new distance claim for a length.

## Reproduction

Run [repeat.sh](repeat.sh) with REPO set to the clone containing the pinned commit and pass the previous outer record as its first argument. The combined script was syntax checked. The constituent steps ran separately. All 12,503 timing rows from the unchanged binary and 7,152 probe rows were checked for structure. Partial and copy controls are explicitly diagnostics. The fresh and standalone timers exclude setup, data preparation and PCS hashing.

The private off-host record is `C:/Users/peter/.codex/artifacts/permute_conv/hier37-peach-TZKamXyh/peach.tar.gz`, SHA-256 `a9b4107de28650878bf4c04ada765465c55c13024e53670442a008039de5a0d3`. It contains new scripts, generated assembly, logs, checked summaries, machine and PMU metadata and build hashes. The previous verified outer archive supplies unchanged encoder sources. Both are documented in RESTORE.md beside the new record. All 77 new manifest entries and the 99 Git source hashes were verified before removing remote scratch.
