# Pipelining the GF256 prefix and mixer on Peach

**Use confirmation ID 3 for further K = 2^20 experiments.** It takes 2.681 ms standalone and 85.75 ms per 32 fresh planes. The [current eight-index scan](../decode/README.md), output order, encoder map and 38-line scratch padding stay fixed. Only the outer schedule changes. This is an experimental SysV kernel with the row count and stride specialized to K = 2^20. Production dispatch is unchanged.

## Full encoder

| ID | Producer | Standalone ms | Reordered repeat ms | 32 fresh planes ms | Outer cycles/input | Inner cycles/input |
|---|---|---:|---:|---:|---:|---:|
| 0 | Original prefix and mixer | 2.8050 | 2.7997 | 89.617 | 5.651 | 6.281 |
| 1 | One tile recycled between cosets | 2.7064 | 2.7060 | 86.563 | 5.253 | 6.283 |
| 2 | Also load prefix before final mixer stores | 2.6859 | 2.6873 | 85.899 | 5.178 | 6.283 |
| 3 | Also start second mixer loads early | 2.6809 | 2.6807 | 85.747 | 5.154 | 6.285 |
| 4 | As 3 with two resident prefix broadcasts per iteration | 2.6834 | 2.6805 | 85.758 | 5.151 | 6.279 |
| 5 | As 4 with tile axes reversed | 2.6802 | 2.6834 | 85.801 | 5.159 | 6.280 |

IDs 3–5 are effectively tied. ID 3 uses the simpler constant schedule and had the best fresh median. Its paired standalone savings at seeds 271, 577 and 1297 were 120, 124 and 131 microseconds. The reordered run saved 124, 119 and 116 microseconds. The fresh sweeps saved 4.05, 3.87 and 3.65 ms. These are measured within-seed differences. Stage cycles come from separate group 3 runs.

## Why the in-place schedule works

One 512-input block requires two 8 KiB prefixes at offsets 0 and 32. Each prefix has eight iterations. Iteration i produces 16 ZMMs for row floor(i/2), parity i mod 2. The mixer needs both parities from all four rows for a column pair. In the existing order, no complete pair is available before the final prefix iteration. This limits opportunities to forward values directly.

Instead, prime the offset-0 prefix once. During its mixer, compute the offset-32 prefix of the same block. During the offset-32 mixer, compute offset 0 for the next block. Wrap the last read to the first valid block. That last unused prefix costs one extra half-block prefix per plane and avoids a separate drain loop.

One prefix iteration produces exactly as much as two mixer pairs consume. Let i index the prefix iteration, j index the two-pair mixer iteration, and k select one of the two pairs. Both i and j run from 0 through 7. Use these offsets in units of 64 bytes.

    offset 0      16i + 2j + k
    offset 32     16j + 2i + k

At mixer iteration j the previous layout releases all 16 slots with that j. The next prefix writes exactly those slots by exchanging the two coordinates. No physical transpose is necessary. [slots.py](slots.py) traced actual linked memory operands across priming and two steady blocks for each finalist. All 512 reads matched the expected phase, row, parity and column, and none of the 640 stores overwrote a pending value.

The earlier [register storage bound](../README.md) still applies. The active prefix tile remains 8 KiB. Large scratch remains 32 MiB plus 608 KiB. The scheduling gain comes from balancing the prefix arithmetic, cached stores and streaming stores. A separate seed-113 control with both original computations in a single assembly function cost 5.643 cycles/input versus 5.659 for the original. Overlapping with a 16 KiB double buffer cost 5.317. In-place recycling with the same constant policy took 5.238. These controls help separate loop overhead from the change in scheduling.

## Register allocation and issue model

[emit.py](emit.py) specializes the hand-written prefix and mixer. The selected mixer uses 18 data vectors, four packed keys, six expanded key registers and four permanent masks. Peak architectural liveness reaches 32 ZMMs. During the first mixer's stores, z4–7 hold the next pair's four odd inputs and z27 holds its coefficient. During the second mixer's stores, z0–3 and z9–12 remain live. The next prefix uses z18–25 in their place, allowing all 16 prefix loads to issue before the eight non-temporal stores. The prefix constants fold into GFNI memory operands. The input hints remain two blocks ahead. No stack references appeared in the linked steady loops. The explicit local tile belongs to the caller.

Per 512 inputs, the arithmetic count stays at 392 affine, 704 GF multiplications, 1,224 XOR, 448 ternary and 576 shuffle instructions. The [optimistic issue model](../README.md) gives 1,672 vector cycles, 1,096 GF cycles and 1,024 store cycles. The selected steady producer reads 38,208 explicit bytes and writes 32,768, versus 36,032 and 32,768 in the original loop bodies. The additional coefficient reads take the load term from 563 to 597 cycles. Neither exceeds the vector term. The selected schedule takes about 2,639 cycles per block, around 63% of that optimistic arithmetic throughput. This model omits several costs including rename stalls and memory latency.

On the pressure screen, streaming the key expansions reduced peak liveness to 26 but cost 5.296 cycles/input versus 5.244 for the compact 32-register version with folded coefficients. Peeling the first and last iterations to forward one or two final-row values per transition saved only 128 or 256 bytes each way per 512 inputs. With folded coefficients, the peeled control took 5.714 and forwarding took 6.199 or 5.808. Neither beat the compact loop. Those results include the larger code footprint.

### Producer counters per input

| Signal | Original | ID 3 |
|---|---:|---:|
| Store queue dispatch stalls | 0.882 | 0.017 |
| FP register dispatch stalls | 1.279 | 1.577 |
| FP scheduler dispatch stalls | 1.461 | 1.537 |
| Backend slots | 22.67 | 19.58 |
| Frontend slots | 0.348 | 0.533 |
| Load event | 1.964 | 2.411 |
| Store event | 2.048 | 2.015 |

The store-queue signal fell by 98%. The register and scheduler signals rose, consistent with higher pressure from overlapping operations. Events can overlap. They are not additive cycle charges. The inner load-queue signal barely moved at 2.118 per input. See the pinned shared/counters.h for raw encodings.

## Distance to 2.5 ms

The first run closed 40.7% of the original time gap. The repeat closed 39.7%. At the observed 11.444 cycles/input in 2.6809 ms, the remaining 0.181 ms is about 0.77 cycles/input. With the current outer, the inner alone would have to get to roughly 5.52. Getting the inner to 5.8 would leave about 0.28 cycles/input for the producer to save.

Next test whether the mixed loop can reduce FP register stalls by varying the number of prefix loads allowed to overlap each store burst independently on the two cosets. Offset 0 and 32 have different arithmetic lengths. The current sweep uses the same timing for both. Keep ID 3 as a control, compare paired stage counters and require a gain in both uninterrupted timing suites. The counters do not establish that this alone can recover 0.77 cycles.

## Verification and replay

All benchmarks ran serially on Peach CPU 2, Ryzen 9 7950X, boost disabled, 4.5 GHz limit, GCC 15.2. Seed 113 screened schedules. Confirmation uses three other plan seeds and the same synthetic payload. Timings are medians within each pass, across reordered passes, then across seeds. Standalone runs used eight warmups, 5 × 41 measured calls and a 4 × 33 repeat. Fresh runs used three warmups and 4 × 5 sweeps of disjoint inputs totaling 512 MiB with 1 GiB retained output. Timing includes both stages and fences. It excludes plan setup, input preparation, allocation, validation and PCS hashing. Counter runs use 3 × 15 measured calls per group and seed. The cycle group was pinned and multiplexed samples rejected.

The dense reference caught two generator errors during development, an omitted load and an incomplete register rename. Both were corrected before accepting the affected sweeps. [report.py](report.py) checked 139 guarded dense comparisons and 38,934 timing rows in the accepted runs. All seven digest groups matched the earlier joint record. [audit.py](audit.py) checks the linked hot loops. The final generator reproduced all five builds' assembly, layout tables, trip counts, bindings and C++ drivers byte for byte.

[repeat.sh](repeat.sh) takes the joint, outer and decode records in that order with REPO set to a clone containing the pinned commit. The combined script was syntax checked and the suites ran separately. The private record and restore notes are under C:/Users/peter/.codex/artifacts/permute_conv/handoff37-peach-ixnwB1Nx. All 136 manifest entries, 99 pinned source files and 17 inherited files were verified off-host before clearing Peach scratch.
