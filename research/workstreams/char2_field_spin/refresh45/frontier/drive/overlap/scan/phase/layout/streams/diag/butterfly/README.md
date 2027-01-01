# Folding XORs in the 43.8% refresh butterfly

[encode_refresh](refresh.h) took **3.386 ms** on five seeds, **3.392 ms** on repeat and **3.385 ms** on five held-out seeds on Peach. Keep c1 (`m123_p3_l24_g20_z9`). This clears 3.4 ms for median throughput. It does not meet a 3.4 ms p95 target.

The input, output, scratch, packed plan, producer and field representation are shared with [encode_diag](../README.md). The same [rate-half map and distance assumptions](../../../../../../../../README.md#map-and-distance) apply. Benchmark seeds are test fixtures.

## Raw encoder

Ryzen 7950X, CPU 2, one thread, 4.5 GHz cap, GCC 15.2 with -O3 -march=znver4. K = 2²⁰ records of 16 bytes. The timer covers both cosets, carry, 32 MiB of output and the final fence. Setup, allocation, input filling, output checking and PCS work are excluded. All benchmarks ran serially.

| Trial | Order | Diagonal ms | Refresh ms | Refresh p95 ms | Below 3.4 ms |
|---|---|---:|---:|---:|---:|
| Five seeds | Repeated | 3.435 | 3.386 | 3.453 | 166/320 |
| Five seeds | Alternating | 3.440 | 3.388 | 3.438 | 179/320 |
| Repeat process | Repeated | 3.441 | 3.392 | 3.444 | 128/192 |
| Repeat process | Alternating | 3.440 | 3.389 | 3.425 | 122/192 |
| Held out | Repeated | 3.434 | 3.385 | 3.439 | 221/320 |
| Held out | Alternating | 3.433 | 3.383 | 3.452 | 219/320 |

Times are medians of 32-call block medians per seed and order. Each block has eight warmups. Repeated mode runs the two implementations in consecutive blocks and alternating switches each call. The p95 uses nearest rank on individual calls in each row. Overall 1,035 of 1,664 calls beat 3.4 ms. Individual calls ranged from 3.360 to 3.661 ms. The matched gain is about 49–51 µs, or 1.4–1.5%. The prior historical 3.447 ms measurement used different seeds and conditions.

[validate.cpp](validate.cpp) checks every packed index, the dense oracle with guarded buffers and read-only setup and input, and whole outputs against the parent on random, zero, singleton and tile-boundary patterns. Timed calls check a final tag. Initial seeds were 113, 271, 577, 997 and 1523. The repeat used 577, 271 and 113. The frozen binary then ran on 24001, 25307, 26627, 27851 and 29123.

## What actually saves registers

There are three distinct quantities here. The number of names for scratch vectors limits which schedules can be expressed. The number of vector instructions writing destinations determines how many new results are produced. The CPU's FP register stall counter measures a run-time resource constraint. They can move in opposite directions.

The fixed [assembly generator](bf.py) keeps zmm0–15 for state and three rolling four-vector slots in zmm20–31. The parent uses four temporaries in the middle butterfly. Until the third input block starts, zmm28–31 are also available. The new schedule borrows those four to defer XORs across levels, releases them before the final gather and emits no stack spills.

For example, when the inverse transform computes `u = a XOR t` and the next level consumes u only as `b XOR u`, emit `VPTERNLOGD b, a, t, 0x96` and never write u. The destination is also an input. For a forward pair, defer the second output and consume it before overwriting the first. At the middle level the same product feeds both branches, so keep it until both updates finish. The generator excludes pending products from the allocation pool.

* The first inverse level absorbs eight final D1 XORs. The second level absorbs four more.
* Two middle inverse boundaries save eight writes. The central shared products save another eight. The following forward boundaries save eight and the last two levels save four.
* In all, the packet goes from 854 vector destinations to 814. Each 128-output packet represents 64 original inputs, predicting 40/64 = 0.625 fewer instructions per input. This matches the retired instruction change. The 28 folds inside the central and final network reduce its 274 instructions to 246. The other 12 occur before the first transpose.
* The first two gathers start at butterfly instruction position 24 with 20 positions between groups and one position of index lead. The last gather starts four positions before the first D2 selectors, splitting each four-index decode from its four loads or inserts with nine positions between groups. Scalar packet and region transitions are unchanged.

The static model counts XMM aliases and implicit ternary destinations. Across the packet body to the final region bookkeeping, mean live architectural registers rise from 26.514 to 27.155, and positions with all 32 live rise from 74 to 85. Disassembly of both linked routines shows three saved integer registers, three stack argument reads, no vector spills and no nested calls.

## Hardware counters

[pmc.cpp](pmc.cpp) alternates versions across three seeds and ten event groups, with 11 measured calls per seed per group. It rejects multiplexing and verifies a full output per group. Entries are medians per original input across both cosets. Stall events overlap. This separate executable includes counter reads, so use the timing harness above for the wall target.

| c1 scan | Diagonal | Refresh |
|---|---:|---:|
| Cycles | 7.854 | 7.748 |
| Instructions | 17.061 | 16.436 |
| FP register stalls | 2.658 | 2.735 |
| FP scheduler stalls | 1.696 | 1.349 |
| Load queue stalls | 0.302 | 0.428 |
| Back-end slots | 27.027 | 26.678 |
| Front-end slots | 2.241 | 2.548 |

Producer cycles were 6.711 and 6.717. The counter build measured 3.430 and 3.406 ms including instrumentation. Its scan gain of 0.106 cycles differs from the 0.212 paired median in the placement experiment. Neither measurement establishes a precise attribution of every microsecond. The important result is that the fastest build reduced work and scheduler stalls while FP register stalls rose slightly.

## Controlled comparisons

[place.sh](place.sh) runs binaries in forward and reverse order on seed 113, with 16 matching scan entry offsets and 32 counter readings per phase per offset. This controls linked entry offsets, leaving differences in internal instruction placement. The table gives medians across position medians for cycles and pooled event medians. Wins compare scan cycles at the same position against the original.

| Schedule | Scan cycles | FP register | FP scheduler | Wins |
|---|---:|---:|---:|---:|
| Parent | 7.927 | 2.680 | 1.672 | — |
| Re-emitted control | 7.861 | 2.628 | 1.690 | 13/16 |
| One temporary per stage and transpose | 7.928 | 2.854 | 1.642 | 9/16 |
| 40 XOR folds | 7.734 | 2.792 | 1.333 | 16/16 |
| Folds and selected gather timing | 7.710 | 2.763 | 1.368 | 16/16 |
| Folds and tighter gather timing | 7.804 | 2.580 | 1.506 | 16/16 |

The control can assign different temporary names when a constant is zero. The folds saved 0.121 paired median cycles against that control and won 16/16. Retiming the gathers saved another 0.016 paired median cycles at 14/16 positions. The narrow schedule reduces mean architectural liveness to 26.148 but still produces 854 vector results.

c2 (`m123_p3_l16_g16_z9`) lowered FP register stalls from 2.667 to 2.605 and measured 3.401 ms repeated and 3.404 ms alternating. c3 (`m123_p3_l16_g18_d6_z8`) lowered stalls from 2.694 to 2.633 but measured 3.438 and 3.432 ms. Its own parent ran slower at 3.472 and 3.468 ms. Only c1 received repeat and held-out testing. No standalone schedule demonstrated both lower FP register stalls and a sub-3.4 ms median.

Other trials varied independent butterfly widths through eight, moved ready inverse quartets into the D1 phase, cached affine matrices in spare registers, changed GFNI operands, and varied index lead and gather order. The s4 constant-table experiment failed output checking because the assembler's .fill representation lost the upper half of each matrix. Its results are discarded. s5 uses explicit .quad entries. No other correctness failure was observed.

## Verification and replay

[equivalent.py](equivalent.py) independently compares packet expressions for the selected schedules. It treats GFNI, shuffles, loads and other operations as opaque terms, simplifies XORs by symmetric difference, and compares all 32 stores plus the next packet's state and inputs. It also checks the scalar trace and surrounding assembly, ignoring prefetch placement. This supplements the dense oracle and linked checks. It is limited to the instruction forms used by these releases.

The off-host directory is `C:/Users/peter/.codex/artifacts/permute_conv/bfly438-peach-DLCug3oO`. It holds sources, configuration, host records, build hashes, ABI checks, models, logs and summaries. Run `python -B verify.py <evidence-directory>` here to check the 233 manifest entries, regenerate assembly and includes in memory for 14 sweeps, three standalone builds and six placement binaries, and verify the packet expressions and summaries. Remote scratch was removed after verification. Regenerate objects and binaries from the saved sources.

Copy the evidence root's sources and labels into a new build directory on Peach. Run these commands sequentially under the existing guard.

~~~sh
bash init.sh
bash release.sh c1 m123_p3_l24_g20_z9
bash repeat.sh c1
python3 -B summary.py
bash place.sh
python3 -B positions.py
bash release.sh c2 m123_p3_l16_g16_z9
bash release.sh c3 m123_p3_l16_g18_d6_z8
~~~

For c1 alone generate refresh.S with `python3 -B bf.py release m123_p3_l24_g20_z9 >refresh.S` after init.sh. Use [refresh.h](refresh.h) and the object list in [release.sh](release.sh). Historical sweeps use their own bf.py, test.cpp, run.sh and args, with the seed list quoted as one argument. The labels outside the releases are experiments.

Next target the slower calls. Compare the same input and route seeds across placements with producer and scan counters recorded on each call. Distinguish slower scratch production from slower routed reads before spending another round on register allocation.
