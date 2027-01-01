# Joint prefetch and load scheduling on Peach

For K = 2^20, use **final ID 3** as the next experimental baseline. It takes 6.308 inner cycles/input and 2.807 ms standalone. The previous schedule took 6.454 and 2.831 ms in the same build. For K = 2^17 through 2^19 keep the previous cached path. These are research benchmarks of the existing GF256 map. The rate, route, arithmetic, output order and setup are unchanged. No production dispatch was changed.

## What changed in the inner loop

The [outer](../outer/README.md) remains tune 17 with streaming scratch, 38 padding lines and two-block input lookahead. The old inner is [epoch 16](../epoch/README.md). ID 0 checks its generated source against that baseline after symbol substitution. [joint.py](joint.py) and [search.py](search.py) emit explicit register assignments and instructions for each variant. The selected schedule is in configs('final')[3].

* At the top of a steady 64-output epoch, issue T1 hints for the next two 64-byte route lines, then the usual 16 T1 hints for one contiguous KiB of the next scratch region in reverse line order. Keep a one-region lead. The last region points the scratch hints at the current region.
* Carry four doubled 16-bit route indices in eax, ebx, r14d and r15d across the branch. Consume them directly after the hints. Launch the last quartet of ZMM chains after 15 arithmetic instructions instead of 10.
* With 96 body instructions left, hint eight scattered records of the next epoch into L1. First hint lane 1 of its first four vectors, then lane 0. Reuse those last four indices across the branch. This costs four additional index loads. The peeled last epoch has no next-epoch hints.

[model.py](model.py) checks the linked steady loops. Each retains 64 routed data loads and 1,024 output bytes. No explicit stack references were found in the scan symbols. Window counts are static maxima over cyclic sequences of 128 instructions. They approximate bursts and do not model physical register renaming.

| Schedule | Instructions | Loads | Hints | Peak live ZMM | Live across branch | Peak loads / 128 | Peak vector writes / 128 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0, carry four data values | 365 | 182 | 16 | 26 | 9 | 119 | 120 |
| 2, carry indices and hint eight records | 377 | 186 | 24 | 26 | 5 | 114 | 108 |
| 3, also hint route lines | 379 | 186 | 26 | 26 | 5 | 114 | 108 |
| 4, carry values and hint eight records | 377 | 186 | 24 | 26 | 9 | 114 | 110 |

The eight seed-113 screens tested 287 entries including controls. They varied region lead and hint order, placement versus demand loads, lane interleaving, matrix residency, indexed hint coverage and lead, route/refresh hints and carrying values versus indices. Dropping all scratch hints cost 23.80 inner cycles/input and keeping alternate lines cost 19.25. A lead of two to four regions gave no reliable improvement. Pinning six common matrices removed 26 loads but reached 32 live ZMMs and did not beat targeted hints. Early screening controls varied substantially. Only use those runs for selection.

## Confirmation

Peach Ryzen 9 7950X, CPU 2, 4.5 GHz nominal, GCC 15.2. All runs serial. Each cell uses medians within passes, then across reordered passes, then across seeds 271, 577 and 1297. Three warmups per trial. The main timer has no stage reads. Separate pinned, nonmultiplexed core counter groups bracket the stages. PMU rows use cycles or event counts per original 16-byte input, with two outputs per input. Token stalls can overlap.

| Measure | 0 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|
| Inner cycles, 4 × 23 | 6.454 | 6.333 | 6.308 | 6.332 |
| Outer cycles, same run | 5.671 | 5.667 | 5.665 | 5.665 |
| Inner FP register stalls | 1.525 | 1.294 | 1.266 | 1.343 |
| Inner FP scheduler stalls | 0.491 | 0.484 | 0.540 | 0.430 |
| Inner load queue stalls, 4 × 15 | 2.087 | 2.152 | 2.090 | 2.141 |
| Standalone ms, 6 × 41 | 2.831 | 2.810 | 2.807 | 2.808 |
| Repeat ms, 5 × 51 | 2.832 | — | 2.805 | 2.813 |
| Fresh 32 planes ms, 4 × 5 | 90.881 | 90.574 | 89.850 | 90.200 |

ID 3 took 6.358, 6.306 and 6.308 cycles. Its fresh sweep beat ID 0 on each seed. The small differences between 2, 3 and 4 are sensitive to run conditions. On seed 271 the original standalone comparison was 2.831 versus 2.834 ms while the separately emitted copies (6 and 7) took 2.828 versus 2.798. In the repeat, 271 was slow across the board at 2.904 versus 2.900. The other two repeat seeds saved 27 and 30 microseconds. A roughly 1% overall gain is plausible. Do not rely on individual microseconds.

The clearest counter change is lower FP register pressure. The load queue event is almost unchanged. On seed 271 the L2 source fill count went from 1.722 to 1.729 lines/input and DRAM source fills from 0.00267 to 0.00275. These core events cannot measure all memory traffic. ID 1, which carries indices without the extra hints, took 6.515 on this seed. The additional hints and scheduling work together.

## Residency and size dependence

[hot.cpp](hot.cpp) replays the scan with the original 8,192-record regions, seed 271, and a fresh output range for each prefix in a pass. It resets state and fences at each prefix. The last region's hint wrapping, reset frequency and sampled routes all change with prefix length. This is a locality diagnostic. All prefixes were compared with the corresponding reference output. Four passes of 17 calls per counter group gave the following medians.

| Regions | Active scratch + route + refresh | Old cycles | ID 3 cycles | ID 3 load queue stalls |
|---:|---:|---:|---:|---:|
| 4 | 592 KiB | 5.818 | 5.569 | 1.603 |
| 64 | 9.25 MiB | 6.087 | 5.929 | 1.939 |
| 256 | 37 MiB | 6.537 | 6.270 | 2.135 |

Only the L2-sized replay met 5.6 for ID 3 at the large region size. Combining it with the [earlier](../hierarchy/README.md) 336 KiB outer replay at 5.116 gives a hypothetical 10.685 cycles or 2.490 ms. That leaves only 0.044 cycles below the 10.729 budget. Those two separate replays do not demonstrate feasible simultaneous residency. At the actual 5.665 outer cost, even 5.600 inner implies 2.625 ms before overhead.

Fresh-plane sweeps use 512 MiB input and 1 GiB output. They exclude setup, input preparation and PCS hashing. For smaller K we tested cached outer 30 with one padding line, seeds 271 and 577, three passes of four sweeps.

| K | Planes | Previous ms | ID 3 ms |
|---|---:|---:|---:|
| 2^17 | 256 | 76.82 | 76.93 |
| 2^18 | 128 | 77.02 | 77.05 |
| 2^19 | 64 | 85.25 | 88.14 |

At 2^19 the old cached inner already took 5.578 cycles. ID 3 raised that to 5.929 and FP register stalls rose from 0.933 to 1.324. Retain the old cached schedule. For the large plane, next vary scratch and route/refresh residency independently at a constant 256-region iteration count. Use that split to estimate the payoff before attempting a producer layout change. Any proposed layout must include the actual producer, preserve scan order and pay for all shuffling.

## Checks and reproduction

722 guarded dense output comparisons passed in the accepted matrices. Per-suite verifiers checked 62,394 timing rows, and [report.py](report.py) matched digests across 28 size/seed/plane groups. The replay adds 2,448 separate samples. An early six-matrix allocator collided with a carried register and failed a dense check before timing. Its failed source and log are retained separately. The corrected allocator reserves z30 through z26 and z21, and the full matrix was rerun.

[repeat.sh](repeat.sh) takes the verified earlier outer archive with REPO pointing to the pinned Git clone. The combined driver was syntax checked. Its constituent measurements ran separately. The final generator reproduced all ten builds' scan assembly, bindings and static tables. The private record and recovery notes are under `C:/Users/peter/.codex/artifacts/permute_conv/joint37-peach-Y07ykJqc`. The 1,014 manifest entries and 99 pinned source hashes were verified off-host before reclaiming Peach scratch.
