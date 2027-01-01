# Spacing the 16-byte scratch loads on Peach

**Keep confirmation ID 2 as the experimental baseline at K = 2^20.** The same schedule is validation ID 1. It keeps the [eight-index scan](../decode/README.md) in its original lane order and moves independent arithmetic between later loads. The [coset-specific producer](../coset_timing/README.md) stays at ID 3. Rate, map, preparation, workspace sizes, hint targets and output layout stay fixed. This experiment does not change production dispatch.

## Full encoder

| Paired run | Control | Selected | Median paired saving across seeds | Passes won |
|---|---:|---:|---:|---:|
| Standalone, 5 × 35 calls | 2.66663 ms | 2.65972 ms | 6.91 µs | 15/15 |
| Reordered, 4 × 37 calls | 2.66530 ms | 2.66164 ms | 3.68 µs | 10/12 |
| Separate build, 5 × 39 calls | 2.67237 ms | 2.66249 ms | 4.72 µs | 14/15 |
| Fresh 32 planes, 4 × 5 sweeps | 85.4617 ms | 85.2625 ms | 0.234 ms | 12/12 |
| Separate build, 4 × 4 sweeps | 85.5326 ms | 85.3763 ms | 0.156 ms | 12/12 |

The control in this run was itself faster than the 2.676 ms historical result. Use within-build comparisons. The columns give medians within passes, across passes, then across three plan seeds. The paired saving is the median of within-seed differences, which can differ from the difference of the first two columns. Passes share the same hardware and inputs. The two closest neighboring schedules were essentially tied on fresh data in the validation build.

## Model and schedule

Each steady epoch consumes 32 inputs and writes 64 records. Sixteen concurrent ZMM construction chains each start with one 16-byte load followed by three memory-source inserts. Eight scalar indices are carried into the epoch. A later stream of 56 route reads and 64 scratch uses gives 120 memory instructions to schedule around the arithmetic before the next eight indices. The control puts 15 intervening instructions after the first 48 scratch uses. Wider spacing can expose more independent work but can also delay completion of the vectors needed by the next GF operations.

The selected tuple in [emit.py](emit.py) is **(16, 4, 0, 76, 35, 2)**. The first 16 uses stay fixed and the subsequent waves keep four parallel chains in order. After position 76 of the 120 memory instructions, the generator checks every two instructions for arithmetic it can advance, ramping the requested count toward 35. It moves an operation only once every required input vector is complete. There are no delay instructions. This preserves the two route hints, 16 next-region hints and eight indexed T0 targets. Route read order stays fixed and its median distance to scratch use increases from 12 to 13 instructions.

[The linked audit](audit.py) measures the 48 adjacent lane gaps per epoch and counts cyclic peaks over 128 instructions. These are instruction distances and architectural register lifetimes. Out-of-order execution and physical register renaming can change the hardware timing.

| Confirmation ID | Schedule | Median / mean gap | Peak loads / scratch uses | Peak / mean live ZMMs | Live across branch |
|---|---|---:|---:|---:|---:|
| 0 | Control | 8 / 7.67 | 114 / 60 | 26 / 14.56 | 5 |
| 1 | Eight chains and arithmetic interleaving | 15.5 / 14.17 | 110 / 54 | 26 / 15.05 | 5 |
| 2 | Arithmetic interleaving only | 8 / 9.88 | 110 / 54 | 26 / 14.80 | 5 |
| 3 | Eight chains only | 12 / 11.67 | 114 / 60 | 26 / 14.81 | 5 |
| 4 | Aggressive spreading | 15 / 12.58 | 89 / 40 | 22 / 13.44 | 5 |
| 5 | Staggered chains and later arithmetic | 16 / 18.10 | 111 / 56 | 26 / 15.27 | 5 |

IDs 0 and 2 both have 375 instructions, 182 loads, 2,672 explicit read bytes, 1,024 store bytes and 26 prefetches. Peak vector destinations per 128 instructions fell from 107 to 104. No hot loop contained stack references. The arithmetic issue model and minimum byte traffic are unchanged.

## Inner counters per input

| ID | Cycles | Load queue | FP registers | FP scheduler |
|---|---:|---:|---:|---:|
| 0 | 6.296 | 2.123 | 1.214 | 0.544 |
| 1 | 6.279 | 2.066 | 1.177 | 0.720 |
| 2 | **6.267** | 2.060 | 1.201 | 0.678 |
| 3 | 6.285 | 2.096 | 1.171 | 0.616 |
| 4 | 6.992 | 0.824 | 1.494 | 2.293 |
| 5 | 6.276 | 1.972 | 1.185 | 0.777 |
| 6, split one quartet into independent halves | 6.293 | 2.073 | 1.324 | 0.457 |
| 7, finish refresh in next epoch | 6.286 | 2.185 | 1.220 | 0.484 |
| 8, carry four partial vectors | 6.311 | 2.171 | 1.255 | 0.446 |

The selected scan reduced the load-queue event about 3%. The separate build measured 6.294 → 6.282 cycles and 2.117 → 2.070 load-queue events. The aggressive schedule cut the event by 61% while slowing the inner by 11%. Its much larger FP scheduler signal is consistent with a shift in where dispatch blocks. The counters can overlap. A stall count does not measure recoverable cycles. Cycles and load-queue counts are from group 3, the FP events from group 4. In the primary build groups 4 and 5 also put ID 2 at 6.264 and 6.265 cycles.

## Coverage and replay

Peach CPU 2, Ryzen 9 7950X, 4.5 GHz limit, boost disabled, GCC 15.2. All benchmarks were serial. Seed 113 screened chain width and skew, arithmetic distribution, early loads in the previous epoch, combined schedules, two-half construction, moving the refresh tail to the following epoch, and two timing grids. Layout IDs are local to each phase. Each screen uses up to 36 distinct instruction sequences. The 31-way halves screen includes all nonempty quartet subsets with immediate or delayed joins. The final grids concentrate on the late burst. The separate validation build compares the selected (76,35,2) timing to (80,32,2) and (76,42,2).

The other three seeds were 271, 577 and 1297, with the same deterministic payload. Standalone calls used eight warmups and regenerated input outside the timer. Fresh sweeps used three warmups and reused scratch between disjoint planes with 512 MiB input and 1 GiB retained output. Timings include both stages and fences. They exclude preparation, allocation, validation and PCS hashing. Counter runs have stage readings and used four passes of 17 calls per group, then four of 19 in the validation build. The timing comparisons use uninterrupted encodes.

[report.py](report.py) checked 322 guarded dense comparisons and 77,724 timing rows. The linked trace checked each route-to-lane assignment and indexed hint across three steady iterations and the peeled last iteration. All seven digest groups matched the prior joint record. The final generator reproduced all ten sets of assembly, C++ drivers, layouts and bindings. [repeat.sh](repeat.sh) uses the joint, outer, decode and coset timing records in that order, with REPO pointing to the pinned Git clone. The combined script was syntax checked and the individual suites ran separately. Private results and restore notes are in C:/Users/peter/.codex/artifacts/permute_conv/spacing37-peach-CNo1h212. All 246 manifest entries, 99 Git files and 18 inherited files were verified off-host before removing Peach scratch.

## Recommendation

At about 2.66 ms and 11.35 cycles/input, the remaining 0.16 ms is roughly 0.69 cycles/input. The best paired scan improvement was only about 0.03. I would move on from spacing alone. Next measure the benefit of improving scratch locality while preserving each 64-byte producer store. Within each region, order whole lines by their first use and rewrite the route to preserve every lane. Compare the scan benefit against the cost of routing those stores and reading the extra plan data. Keep the full encoder as the acceptance test.
