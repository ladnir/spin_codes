# Four independent GF256 planes in one ZMM

Keep the [eight-index single-plane kernel](../decode/README.md). With the same GF256 map and native output, four-plane SIMD took **117.84 ms versus 89.66 ms** for 32 planes on Peach. It retired 11.3% fewer instructions per input while using 31.4% more time. No production dispatch or parameter changes.

## Complete encoding pipeline

Each sweep consumes 512 MiB of disjoint synthetic plane-major input and leaves 1 GiB of native striped plane-major output. Each plane has 2^20 records of 16 bytes. All planes share a plan. The timer includes the outer, scratch writes, scan, layout conversion and fences. Input generation, allocation, plan preparation including any inverse route, validation and PCS hashing are outside. This measures the encoding part of the PCS workload. No commitment or opening was timed.

| ID | Path | Seed 271 ms | 577 | 1297 | Median ms | ms/plane | Cycles/input | Instructions/input |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | Current encoder, serial | 89.66 | 89.80 | 89.65 | 89.66 | 2.802 | 11.95 | 21.60 |
| 12 | Four planes, routed stores and sequential scan | 117.25 | 119.02 | 117.84 | 117.84 | 3.683 | 15.70 | 19.17 |
| 1 | Four planes, sequential rows and indexed scan | 129.84 | 129.99 | 130.17 | 129.99 | 4.062 | 17.32 | 19.20 |
| 2 | As ID 1 with full pack and unpack passes | 237.31 | 236.22 | 237.29 | 237.29 | 7.415 | 31.62 | 19.34 |

[Fresh sweeps](fresh.in) ran serially on Peach CPU 2, Ryzen 9 7950X with boost disabled and 4.5 GHz limit, GCC 15.2. Two warmups per variant and pass, four reordered passes of five sweeps per seed, median within pass, then across passes and seeds. Each repeat revisits the same large buffers. The payload is fixed across plan seeds. Timing has no intermediate counter reads. Seed 271 was also used for screening.

## What changed

[The generator](planes.py) uses four 128-bit lanes for the same logical record across four planes. One epoch emits 64 records per plane from 128 original input records total. The old scan performs four separate epochs, assembling 64 ZMMs with 256 routed record loads including 192 inserts. The new scan uses 64 whole-line loads. ID 1 reads 64 indices. In ID 12 the producer looks up 64 inverse offsets per equivalent epoch and writes full lines directly to scan order. The scan prefetches two 4 KiB epochs ahead. The inverse is possible because each route row is a permutation.

The prefix still works on eight 16-vector iterations per coset. The mixer broadcasts each byte key across all four planes, replacing lane expansion. The scan needs 16 state vectors instead of four. It processes one four-state group at a time, with four feedback accumulators, four input vectors and up to six emission temporaries. The 16-point refresh uses the vacated temporary registers. Output index i goes to 4(i mod 16) + floor(i/16) within each plane's epoch. Sixteen 4 by 4 lane transposes and four streaming destinations implement the conversion.

[Linked assembly census](audit.py) per equivalent scan epoch, counting explicit operands including local tiles. Live counts are simultaneous architectural names. Peak liveness is separate from physical register exhaustion during out-of-order execution.

| Path | Instructions | Peak ZMM | Loads | Read bytes | Written bytes | Lane inserts | Shuffles |
|---|---:|---:|---:|---:|---:|---:|---:|
| 4 × current joint1 | 1500 | 26 | 728 | 10688 | 4096 | 192 | 96 |
| ID 1 quad0 | 1160 | 30 | 377 | 9576 | 8192 | 0 | 128 |
| ID 12 quad8 | 1100 | 30 | 313 | 9448 | 8192 | 0 | 128 |
| ID 27 quad18, drain on last group | 1068 | 32 | 297 | 8424 | 7168 | 0 | 128 |
| ID 36 quad22, packed output | 844 | 30 | 249 | 5352 | 4096 | 0 | 0 |

No stack references appeared in the assembly hot loops. Prefix peaks were 22 and 25. The mixer peak fell from 32 to 24. ID 12 trades away 1,240 bytes of explicit reads for 4,096 more bytes of stores per epoch versus the current scan. The 4 KiB output tile is intentional. Operand bytes do not measure traffic to DRAM.

### Footprint and conversion budget

* ID 0 reuses 32 MiB of scratch plus 608 KiB of row padding across planes. ID 1 uses 128 MiB plus 608 KiB. Each region grows from 128 to 512 KiB before padding. Two wide regions consume a full 1 MiB L2 before adding any other data.
* ID 12 uses 128 MiB without padding and an 8 MiB inverse table in place of reading the 4 MiB forward table during the scan. Both paths move the same 128 MiB of useful scratch payload each way per quartet. Capacity and access order differ.
* The tiled path adds a 32 KiB input tile and 4 KiB output tile to the existing 8 KiB prefix workspace. These phases are separate. Even the input and prefix tiles together exceed the core's 32 KiB L1D. The harness allocates the maximum buffers once for all IDs. These figures describe active data, excluding allocation rounding.
* Separate passes require 64 MiB packed input and 128 MiB packed output per quartet. Their writes and subsequent reads add 384 MiB of logical traffic per quartet or 3 GiB per sweep. ID 2 spent 3.01 cycles/input packing and 10.05 unpacking in the instrumented sweep.

## Where the time went

[32-plane diagnostic runs](cost.in) used three reordered passes of three sweeps per seed with counters between stages. Units are per original 16-byte input. Core is the paired producer plus scan count before taking medians. Separate phase medians need not add exactly. ID 12 includes tile conversions in the two stages. ID 36 uses the inverse route with packed input and linear packed output. ID 37 uses the forward route with linear packed output. Both convert back for validation.

| ID | Producer cycles | Scan cycles | Core cycles | Scan load queue | Scan store queue | Scan FP register |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 5.67 | 6.30 | 11.97 | 2.121 | 0 | 1.22 |
| 12 | 7.87 | 7.82 | 15.67 | 0.0005 | 2.096 | 3.35 |
| 2 | 7.78 | 10.46 | 18.25 | 0.075 | 0 | — |
| 36 | 9.13 | 7.33 | 16.44 | 0.014 | 0 | 5.25 |
| 37 | 7.78 | 10.75 | 18.54 | 0.100 | 0 | — |

The raw dispatch stall events are 0x2ae, 0x4ae and 0x20ae from the pinned counter harness. They may overlap and cannot be added as a cycle breakdown. ID 12 virtually eliminated the load-queue signal. Store-queue and register stalls grew, and the producer accounted for roughly 60% of the cycle gap. With separate conversions omitted, the best measured linear packed core still took 16.44 cycles/input. That diagnostic includes the cache state left by packing. It is neither a lower bound nor a measurement of a redesigned PCS.

On the shorter [four-plane control](confirm.in), draining the last group directly in ID 27 cut scan store-queue counts from 2.10 to 0.96. Peak liveness reached 32 and the FP register signal rose from 3.49 to 5.21. Scan time increased from 7.91 to 8.74 cycles/input. Spreading transposes through refresh took 8.98. Four-plane timings depend on the smaller active footprint. Use the 32-plane comparison for decisions.

## Scope and replay

[bench.cpp](bench.cpp) and [extra.inc](extra.inc) bind fixed assembly entry points. Input rows give seed, planes, repetitions, passes, event group and order. IDs use digits, lowercase letters then A and B for 36 and 37. Zero repetitions selects a full dense comparison.

* IDs 0–9 cover baseline, tiled, full conversion, separate output, extraction, hint controls and input prefetch.
* 10–15 vary sequential T1 distance over 0, 1, 2, 4, 8 and 16 epochs. 16–21 use indexed T1 at 2 through 64 epochs. 22–26 vary padding.
* 27–31 test early or interleaved transpose and direct prefix inserts. 32 uses packed striped output with inverse stores. 33 drains the final group with a forward route. 34–35 prefetch input. 36–37 use packed linear output.

All 38 IDs passed a full dense reference comparison on four distinct planes. The [report](report.py) checked 69 dense sweeps, 2,913 timed sweeps and 13,605 timing rows. The one-plane and full 32-plane output digests matched the earlier joint record on all three seeds. Digest checks on timed passes cover the final sweep in each pass. Report stage numbers 0 through 5 mean pack, producer, scan, unpack, total and paired core. The ms column always covers the full call.

[repeat.sh](repeat.sh) takes the joint, outer and decode archives in that order, with REPO pointing at the pinned clone. The combined script was syntax checked. We ran its constituent suites separately. It replays all IDs with the latest build. Exact phase snapshots and restore notes are in C:/Users/peter/.codex/artifacts/permute_conv/planes37-peach-FOLYpDQe. All 91 record files, 99 Git sources and 17 inherited files were checked off-host before clearing remote scratch.

**Next experiment.** Keep the 32 MiB single-plane design. Isolate how much time the producer spends feeding the mixer from the 8 KiB prefix tile. Compare the existing handoff against a schedule that consumes each ready subset earlier, preserving row order and the two-block input lead. Use the linked live ranges to bound the subset size before generating schedules. The [outer analysis](../README.md) shows why a fully register-resident tile is unrealistic. Require an improvement on the same uninterrupted 32-plane sweep.
