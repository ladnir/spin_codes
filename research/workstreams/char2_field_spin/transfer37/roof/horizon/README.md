# Route and scratch prefetch horizons on Peach

**Keep [joint ID 3](../joint/README.md).** Moving scratch delivery from one to two regions ahead occasionally saved around 0.02 cycles/input, then lost about 0.54 on repeat. The one-region control was stable. No schedule in this study sustained the 5.8 inner or 2.5 ms full-encode target. The encoder map, rate, outer producer, scratch layout, data order and output stores are unchanged. This is a research harness only.

## Timing model and implementation

One original input is 16 bytes. Each region has 128 epochs of 64 outputs or 32 inputs apiece. At 6.3 cycles/input an epoch takes about 202 cycles and a whole region about 25,805. The steady scan issues 16 reverse-order T1 scratch hints per epoch (1 KiB), two T1 route hints (128 bytes) and eight indexed T0 hints for the next epoch. The first two streams cost 36 bytes of hinted addresses per original input, before any overlap with demand or hardware prefetch. Moving both out by one region adds 144 KiB of lookahead. The total data per region including refresh is 148 KiB. Actual residency depends on the overlapping streams, padding, associativity and cache replacement.

[emit.py](emit.py) generates explicit assembly bound at compile time to the existing producer. These kernels specialize K = 2^20. Fixed row length frees r8 as the route prefetch displacement, set once per region. r13 streams scratch and r12 normally holds the row stride. The split route schedule issues the first hint before the 16 scratch hints, the second about 160 instructions later. The same 379 instructions, 186 explicit loads, 26 hints, 64 routed records, 1,024 bytes of stores, 26 peak live vector registers and five vector registers live at the branch remain in the steady loop. The linked scan check found no explicit stack references in the hot loop. The baseline assembly was taken directly from the verified previous run.

The route displacement falls back to zero if the shifted span would exceed the table. The last scratch targets are redirected to in-bounds rows. Fractional leads explicitly cross the 38-line pad, preserving all four carried addresses. The generator checks row arithmetic and preserves all original arithmetic and demand operations. One early split-distance generator rewrote the row end as well as the hint comparison. The dense guard rejected it before any timing. The corrected version asserts both operands and passed the complete rerun. The rejected source and log are retained separately.

## Search

Eight serial 36-entry screens on seed 113 included repeated controls. Each entry had a guarded dense comparison then three reordered passes of 15 calls after eight warmups. [plans.py](plans.py) gives the exact IDs. [report.py](report.py) verifies the run matrices and reports medians.

| Screen | Variation | Best inner cycles including controls |
|---|---|---:|
| grid | Scratch 1–4 regions, route 1–512 epochs | 6.315 |
| route | T0, explicit vector reads, no route hints, near plus far | 6.311 |
| phase | Place route pair inside, after or across scratch burst and arithmetic | 6.290 |
| weave | Spread disjoint scratch lines across multiple future rows | 6.289 |
| delivery | Change scratch locality hint or explicitly read a subset | 6.315 |
| shift | Fractional scratch lead from 1.125 to 2.875 regions | 6.293 |
| pilot | Add sparse hints 2–4 rows ahead to the ordinary burst | 6.278 |
| split | Separate the route lines and tune short leads | 6.279 |

The winner of the pilot screen was the repeated split control, without the sparse hints. In the delivery screen moving all scratch hints to T0 took 14.05 cycles with 6.30 load queue stalls/input at one region versus 6.32 cycles and 2.08 stalls for the original. Replacing route hints by explicit vector reads cost at least 6.51 cycles in the route screen. The horizontal grid shows that a larger route lead cannot reliably rescue a long scratch lead.

## Confirmation and reversal

Peach Ryzen 9 7950X CPU 2, nominal 4.5 GHz, GCC 15.2. Seeds 271, 577 and 1297. Medians within reordered passes, across passes, then across seeds. Pinned per-thread nonmultiplexed PMU groups were collected in separate runs. Inner cycles here use the load queue group. Standalone and fresh timers have no intermediate counter reads. The 32-plane sweeps use 512 MiB disjoint input and retain 1 GiB of output, excluding setup and PCS hashing. All hint instructions are charged.

| Measure | 0, original | 1, two rows / split | 2, two rows / pair after burst |
|---|---:|---:|---:|
| Initial inner, 4 × 21 | 6.297 | 6.293 | 6.287 |
| Initial standalone ms, 5 × 41 | 2.805 | 2.799 | 2.804 |
| Fresh 32 planes ms, 4 × 5 | 89.798 | 89.633 | 89.718 |
| Repeat inner, 4 × 25 | 6.311 | 6.843 | 6.866 |
| Repeat standalone ms, 6 × 41 | 2.798 | 2.911 | 2.919 |
| Repeat inner load queue stalls/input | 2.059 | 2.229 | 2.201 |
| Repeat outer cycles/input | 5.667 | 5.667 | 5.663 |

ID 1 had already taken 2.919 ms on seed 271 in the initial comparison. In the repeat the separately emitted copies of 0 and 1 took 2.800 and 2.911 ms. The fresh-plane saving of 0.18% for ID 1 is too small to justify the downside. With both streams two regions ahead ID 4 took 6.325 on group 3. With both at three and four regions, group 6 gave 7.602 and 7.005 respectively versus 6.312 for 0.

## Fixed-seed check

Twelve fresh process launches of the same binary used seed 1297, alternating initial trial order, four reordered passes of 19 calls per variant. IDs 0 and 3 use one scratch region. IDs 1 and 2 use two. IDs 1 and 3 split the two route hints identically. The first eight launches measured the source of fills, two measured prefetch/miss events and two measured fills from DRAM by request type.

| Schedule | Median inner over 12 launches | DRAM fills/input, first 8 |
|---|---:|---:|
| 0, original | 6.310 | 0.00273 |
| 1, two rows / split | 6.853 | 0.00522 |
| 2, two rows / pair | 6.879 | 0.00526 |
| 3, one row / split | 6.309 | 0.00271 |

In 11 of 12 launches both two-region schedules exceeded 6.8 cycles. Both one-region schedules stayed between 6.29 and 6.33. Group 7 showed demand DRAM fills of 0.00228 vs 0.00446 per input for IDs 0 and 1. The L2 source fill rate stayed close to 1.73. Even in the fast two-region launch DRAM fills were higher than the control. These are associations. The experiments isolate the effect of scratch distance under these conditions, but cannot identify a specific hardware replacement policy or attribute all delay to DRAM. A PMU fill count does not measure total traffic or a disjoint stall duration.

## Decision

The [residency experiments](../residency/README.md) reached 5.78 by explicitly reading selected rows outside timing. Extending the lead does not reproduce those conditions cheaply. At 4.5 GHz the 2.5 ms budget is 10.729 cycles/input. Even 5.8 inner plus the measured 5.67 outer implies about 2.67 ms.

Next, keep the one-region control and test a different way to reduce the dependency from each 16-bit route load to its 16-byte scratch access. Compare loading the next route packet into vector registers and extracting addresses in groups with a scalar schedule that decodes more indices ahead. Count extra moves and extraction dependencies, register pressure and spills first. Require a steady gain across fresh processes and charge the full encode. The result here gives little reason to spend another pass tuning long-distance hints alone.

## Reproduction

[repeat.sh](repeat.sh) expects REPO to point to the pinned clone and takes the prior joint and outer records in that order. The driver was syntax checked. Its constituent steps ran separately. The final generator reproduced all nine builds' generated assembly, layouts, bindings, benchmark and verifier files. The accepted matrices include 318 guarded dense comparisons and 73,824 validated timing rows. All seven output digest groups matched the archived results.

The off-host record and restoration notes are at `C:/Users/peter/.codex/artifacts/permute_conv/horizon37-peach-CG8TV4rh`. All 506 entries, 99 pinned Git files and 15 inherited files were checked before removing Peach scratch.
