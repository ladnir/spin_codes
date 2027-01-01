# GF256 assembly scheduling under register pressure

Use **p3 + mixAsm + s19** as the performance reference. On Peach, the median standalone time for 2^20 inputs fell from 3.641 to **3.516 ms**. A schedule with the same instruction counts as the control got to 3.526 ms. The main gain was available from reordering work.

The low-pressure **s17** is the interesting starting point for software pipelining. It nearly tied s19 with nine fewer live vector registers at peak. Paying for an explicit broadcast at every fixed multiply was counterproductive.

## What changed

These are research kernels for the existing forward map. The experiment uses the full scratch layout and the [earlier assembly methodology](../README.md). The control includes the previous load order and burst prefetch. Timings compare kernels in the same executable. This experiment does not isolate scratch size or establish a new distance result.

* [generate.py](generate.py) writes Intel syntax assembly with explicit registers. [bench.cpp](bench.cpp) binds each triple at compile time. The outer prefix computes high nodes before their siblings and delays the final XOR. Waves of 8, 4 or 2 cap the product temporaries. The two-wide p3 lowers peak live ZMM counts from 27/31 to 22/25 for offsets 0/32, with unchanged loop instruction counts of 91/121.
* The mixer trials serialize column pairs, vary packed versus scalar key loads, split ternaries, or rotate one to four pairs of expanded keys. See [window.py](window.py). The original mixer peaks at 32 registers.
* The scan trials move matrix loads to first use, fold refresh operands into GFNI instructions, replace nine pinned constants by m64 broadcasts, or emit explicit broadcasts. Other variants split ternaries. Ready instructions are ranked by original index plus a weight times (destination indicator minus original last uses). This is a heuristic with fixed register dependencies. The last uses in the priority are estimated from the starting order. We measure actual liveness again on the linked loop.
* s15 through s20 also change the inverse size-eight butterfly. In characteristic two, a + t(a + b) = b + (t + 1)(a + b). Swapping adjacent lanes once and using the adjusted matrix in table entry 19 saves four shuffles per epoch. Both s17 and s19 fold refresh loads. s17 additionally folds the fixed constants and uses weight 120. s19 keeps them in registers and uses weight 65.

## Cost model and linked code

[pressure.py](pressure.py) counts linked loop instructions, vector destinations, aliases and explicit operand bytes, and checks for stack references through rsp or rbp. No such references appeared in the checked assembly loops. The wrapper has deliberate tile storage. Live architectural names and writes are separate proxies for pressure. Neither counts physical registers awaiting retirement.

| Scan per 64 outputs | Peak / mean live | Instructions | Vector writes | Load bytes | Issue floor, cycles |
|---|---:|---:|---:|---:|---:|
| Control | 32 / 24.74 | 378 | 276 | 1760 | 121.5 |
| s8, reordered with late loads | 31 / 22.55 | 378 | 276 | 1760 | 121.5 |
| s10, explicit broadcasts | 23 / 15.78 | 404 | 302 | 1968 | 121.5 |
| s17, folded constants | 22 / 13.48 | 365 | 263 | 2672 | 119.5 |
| s19, pinned constants | 31 / 22.48 | 365 | 263 | 2464 | 119.5 |

For G GF operations, P shuffles and inserts, X logic operations, L/S load/store bytes, A addresses including prefetch and D instructions, use the optimistic issue estimate

    max(G, P, (G+P+X)/2, L/64, S/32, A/3, (D-1)/6).

All five scans store 1024 bytes and use 54 GF and 113 logic instructions. P falls from 76 to 72. The model omits broadcasts and moves in the arithmetic term, dependency delays, cache residency and physical register occupancy. Folded operand bytes count each use even on an L1 hit. The cost of extra destinations is especially visible in s10.

The modeled outer stays at 1672 cycles per 512 inputs. With 16 epochs of s19 that gives 7.00 cycles/input or 1.63 ms nominally. The measured inner alone uses 7.161 × 32 = 229 cycles/epoch, down from 242.5. The model leaves a large unexplained gap. It cannot establish that 3 ms is attainable or that arithmetic throughput is the binding limit.

## Single-core measurements

Peach Ryzen 9 7950X, CPU 2, 4.5 GHz nominal, boost disabled, GCC 15.2. We ran one benchmark at a time. The first screen used seed 113. Seed 271 was held back for the main comparison in this campaign. The rows below use [hold.in](hold.in) with 2^20 inputs. Each elapsed time is the median of six pass medians of 51 calls after three warmups per pass and variant. We reversed and rotated order. The duplicate control measured 3.639 ms. The six s19 pass medians ranged from 3.511 to 3.518 ms.

| Tune ID | Change from control | ms | Outer cycles/input | Inner cycles/input | Inner FP register stalls | Inner FP scheduler stalls |
|---|---|---:|---:|---:|---:|---:|
| 0 | Control | 3.641 | 7.951 | 7.577 | 2.64 | 1.58 |
| 3 | p3 only | 3.608 | 7.803 | 7.588 | 2.64 | 1.58 |
| 8 | Scalar-key mixer | 3.634 | 7.914 | 7.579 | 2.64 | 1.59 |
| 18 | s9 only | 3.561 | 7.952 | 7.250 | 2.26 | 0.64 |
| 19 | s10 only | 3.650 | 7.936 | 7.632 | 3.15 | 0.43 |
| 25 | p3 + s8 | 3.526 | 7.802 | 7.231 | 2.55 | 0.96 |
| 30 | p3 + s17 | 3.518 | 7.797 | 7.168 | 2.08 | 0.90 |
| 32 | p3 + s19 | **3.516** | 7.793 | 7.161 | 2.40 | 1.17 |

The last two columns are overlapping dispatch stall cycles per input from event 0xae, masks 0x20 and 0x40. Do not add them. Stage counters use separate runs of four passes of 33 calls with nonmultiplexed user counters. The wall time field on a stage row covers the whole encode. Use the phase cycle column for attribution.

* Explicit broadcasts reduce scheduler stalls by 73% but raise register stall cycles by about 20%. The 26 extra vector writes per epoch are consistent with higher rename demand. Reducing architectural liveness alone does not predict speed.
* s17 cuts register and scheduler stall cycles by about 21% and 43%. s19 cuts them by about 9% and 26% and does slightly better on fresh planes. The 0.003 ms standalone difference is too small to call a reliable win. The time saved by p3 + s8 already accounts for 92% of the improvement over control.
* In the outer, serial scalar keys move register/scheduler counts from 2.29/3.10 to 3.26/2.25 with little time benefit. In the separate window build, ID 24 is tune ID 32. Window ID 34 saved 0.0061, 0.0045 and 0.0056 ms on seeds 113, 271 and 577. Keep the simpler mixer for now.

## Fresh PCS plane sweeps

Each sweep traverses disjoint planes totaling 512 MiB input and 1 GiB output, reusing scratch. Times exclude allocation, setup, input production, verification and PCS hashing. All final stores stream. Cached scratch also changes the tile and fence, so compare variants within a row. These are encode times only.

| Inputs per plane | Planes | Scratch stores | Control ms | s17 + p3 ms | s19 + p3 ms |
|---|---:|---|---:|---:|---:|
| 2^20 | 32 | Streaming | 121.358 | 117.742 | **117.213** |
| 2^18 | 128 | Cached | 101.070 | 100.287 | **99.792** |
| 2^17 | 256 | Cached | 100.365 | 99.827 | **99.238** |

Seed 271, five sweeps per pass, four passes streaming and three cached. The large sweep improves relative to this build's control. Earlier builds have already run at roughly 117 ms.

## Next test

The full encode fell from 15.536 to 15.000 cycles/input. At 4.5 GHz the target is 12.875. Saving the remaining 0.516 ms requires a further 14.7% reduction. Use s17's headroom to bring forward independent route address calculations and loads for the next epoch while finishing the current feedback. Keep the prefetch sequence fixed first. Compare against unmodified s17 and s19 with the same pass order, checking load queue, register and scheduler stalls as well as elapsed time. Stop extending lookahead when the extra live values offset the gain.

## Reproduction and audit

From the repository root on a quiet Peach host with the pinned Git object, GCC 15 and access to the user PMU, run

    bash research/workstreams/char2_field_spin/transfer37/roof/pressure/repeat.sh

The driver combines the separately run build and measurement steps. It was syntax checked, and a complete cold replay of the combined driver remains untested. Preserve the printed scratch directory off-host before cleanup. For exact historical sources and variants use the archive below. Its shared files and phase-specific snapshots take precedence over later workspace edits.

The input orders use base 36. [verify.py](verify.py) emits decimal IDs. Consult each build's map.inc. Group 2 measures whole calls, group 4 the stall events, and group 6 fills. Phase 0 covers the whole encode, 1 the outer and 2 the inner. Across three suites, 181 dense reference comparisons with guard pages around scratch passed, including repeated controls. The verifier checked 35,934 timing rows including split phases and verified output digest agreement within each input group. These are sampled checks.

* Base source commit `f0656bf4b8807ee942fb04fe41d064578b642fe6`, subtree spin/experiments/char2_field_spin.
* Off-host record `C:/Users/peter/.codex/artifacts/permute_conv/low37-peach-NZEbPQ7W/peach.tar.gz`, with RESTORE.md beside it.
* Archive SHA-256 `b84e8b52276ce9b655a7ec614a8df94732f33213c2f5c5c27e250f6f5de43508`.
* Verified all 222 manifest entries, all 99 pinned source hashes and copies of the local experiment code. The archive includes logs, parameters, generated assembly, host and build records. Regenerate binaries and objdump output from source.
