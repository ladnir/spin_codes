# Decoding route indices earlier on Peach

Use **confirmation ID 1** for further experiments at 2^20 inputs. It holds eight decoded addresses and retains the one-region scratch lookahead of [joint ID 3](../joint/README.md). The gain is small but repeated across samples. The inner costs 6.295 cycles/input against 6.311, leaving 0.495 to reach 5.8. No production dispatch, map, distance or rate change.

## Scheduling model

One 64-output epoch consumes 32 original inputs. At 5.8 cycles/input we have 185.6 cycles. The original kernel takes about 202. Each epoch reads 64 doubled 16-bit indices and assembles 16 ZMMs from 64 routed 16-byte records. Each ZMM needs one initial load and a chain of three lane inserts. Arithmetic, feedback, hint targets, destination and record order stay fixed. The schedule can overlap independent chains and hoist index reads. The index is still needed in a general-purpose register when the scratch load issues.

[emit.py](emit.py) maps successive uses to a circular set of w integer registers. A group of g indices starting at load i can issue as soon as load i+g−w−1 has consumed the last old name. This is a static lifetime constraint. At width eight, issuing four at a time leaves four independent scratch uses between groups. Carrying all eight next-epoch indices through the branch also eliminates four duplicate reads for the eight T0 hints. The original reads 68 route words per steady epoch. ID 1 reads 64.

At K = 2^20 the 16,384-byte route row and 133,504-byte scratch stride are constants. This frees r8 and r12. Saving rbp once in the function prologue and preserving the route end in k2 frees two more names. ID 1 uses rax, rbx, r14, r15, r8, r12, rbp and r11, with the pointer restored 80 instructions before the peeled epoch's pointer increments. No stack memory operands were found in the linked hot loops. An exploratory alternative in the width sweep uses the low bits of a checked 128 KiB aligned output pointer for loop control. No finalist needs that extra alignment.

[plans.py](plans.py) varies register width, number carried, issue group size, timing, paired integer loads, packed packets and explicit vector widening. The eight-index winner issues the next addresses with 112 original body instructions remaining, then uses them for T0 hints and the following epoch. [audit.py](audit.py) traces linked register definitions and scratch uses over three iterations, including the back edge. It checks all 64 offsets and eight T0 targets. The last epoch is peeled. Each output is also compared against the reference in guarded runs.

| ID | Main change | Instructions | Loads | Median distance from route read / final decode to scratch use | Peak loads per 128 instructions | Extractions |
|---|---|---:|---:|---:|---:|---:|
| 0 | Original four scalar indices | 379 | 186 | 4 / 4 | 114 | 0 |
| 1 | Eight scalar, groups of four | 375 | 182 | 12 / 12 | 114 | 0 |
| 2 | Eight with paired 32-bit reads for part of the first group | 379 | 178 | 8 / 8 | 108 | 0 |
| 3 | Packed final 16 indices | 377 | 168 | 12 / 12 | 99 | 16 |
| 4 | Packed current packets after eight carried indices | 383 | 134 | 30 / 13 | 64 | 56 |
| 5 | Carry six packed XMMs and extract all 64 | 383 | 126 | 122 / 12 | 62 | 64 |
| 6 | Widen groups of four with vpmovzxwd | 391 | 142 | 32 / 12 | 66 | 56 |
| 7 | Seven scalar with no mask save | 376 | 183 | 13 / 13 | 114 | 0 |

Distances are differences of instruction positions. Out-of-order execution and register renaming can change the actual lead substantially. All rows peak at 26 live architectural vector registers. ID 5 carries 11 vector registers across the branch versus five on ID 0. [pressure.py](pressure.py) counts cyclic windows. The static model predicts much less load pressure for ID 5 and a new burst of up to 56 vector extractions per 128 instructions. At a 185.6-cycle budget ID 5 needs 0.345 extractions per cycle in addition to the original vector work. It still needs 64 indexed scratch loads. Actual pipeline conflicts are measured below.

## Hardware measurements

Peach Ryzen 9 7950X, logical CPU 2, nominal 4.5 GHz, GCC 15.2. All timings serial. Screening used seed 113, 234 entries including controls, three reordered passes of 15 calls after eight warmups. Confirmation used 271, 577 and 1297. Cells use medians within each pass, across reordered passes and then across seeds. Pinned user-mode PMU groups were checked for multiplexing. The inner cycles and load queue stalls use group 3 (4 × 19), FP register and scheduler events group 4 (3 × 17). Counts per original input can overlap. Do not add them.

| ID | Inner cycles | Load queue stalls | FP register stalls | FP scheduler stalls |
|---|---:|---:|---:|---:|
| 0 | 6.311 | 2.064 | 1.251 | 0.534 |
| 1 | **6.295** | 2.100 | 1.208 | 0.554 |
| 2 | 6.297 | 1.690 | 1.337 | 0.748 |
| 3 | 6.328 | 1.210 | 1.908 | 0.702 |
| 4 | 6.649 | 0.245 | 2.180 | 1.584 |
| 5 | 6.745 | 0.215 | 2.252 | 1.646 |
| 6 | 6.931 | 0.359 | 1.949 | 1.898 |
| 7 | 6.297 | 1.757 | 1.310 | 0.811 |

The packet carry in ID 5 reduces load queue stalls by 90% and slows the scan by 6.9%. A separate load event falls from 6.740 to 4.826 per input. The extraction and register pressure cost offsets this benefit. ID 1 lowers retired instructions per input by about 0.124 in the complete encoder, consistent with removing four instructions per 32 inputs. Its load queue event is slightly higher. The scalar win cannot be attributed solely to hiding latency.

A necessary control was the placement of the route end restore. The first mask-save sweep slowed down even at width four. With the same four-index schedule, restoring r11 immediately before the region-end comparison took 7.283 cycles/input (ID 8). Moving that restore earlier in the peeled epoch took 6.308 (ID 9). DRAM source fills changed from 0.00474 to 0.00275 per input. This is a measured sensitivity to placement. The microarchitectural mechanism is unresolved. All mask-based finalists use the early placement except the deliberate late control.

## End-to-end check

| Measure | Original | Eight scalar | Paired integer | Seven scalar |
|---|---:|---:|---:|---:|
| Standalone ms, 5 × 41 | 2.80675 | 2.80168 | 2.80396 | 2.80478 |
| Reordered repeat ms, 4 × 31 | 2.80508 | 2.79997 | 2.80125 | 2.80139 |
| Fresh 32 planes ms, 4 × 5 | 89.719 | 89.641 | 89.729 | 89.717 |

Standalone includes both stages without intermediate reads. Preparation, plan construction and PCS hashing are excluded. The fresh sweep streams 512 MiB of disjoint inputs and retains 1 GiB of output after three warmups. The paired ID 1 savings on the three seeds were 4.40, 4.05 and 5.07 microseconds standalone and 0.192, 0.064 and 0.197 ms per 32-plane sweep. The difference of medians and median of differences need not coincide.

Twelve new processes holding seed 1297 fixed alternated the initial order. ID 1 beat ID 0 on all 12 inner comparisons, with median paired savings of 0.0184 cycles/input. The results show no sign of the large [two-region slowdown](../horizon/README.md) in these launches. ID 7 was close and uses one fewer GPR. The comparison is host-specific.

## Where to go next

At 6.295 the inner still needs to save about 15.8 cycles per 64 outputs. The eight-register schedule saves only about half a cycle per epoch. Even a 5.8 inner with the measured 5.64 outer projects to about 2.67 ms. Reaching 2.5 ms requires a producer improvement too.

For the next experiment, isolate the cost of assembling the four 16-byte lanes per ZMM. For PCS with shared routes, model a four-plane layout in which one scratch line holds the same record from four planes. This could replace four address calculations and three inserts with a single aligned load. First count the added live state, required lane shuffles, producer transposition and scratch footprint. Charge conversion to and from the actual PCS layout and compare a complete fresh sweep. This is an untested batching hypothesis and cannot improve the standalone case by itself.

## Reproduction

[repeat.sh](repeat.sh) takes the earlier joint and outer archives, in that order, and REPO points to the pinned Git clone. The combined driver was syntax checked and the constituent runs completed separately. The final generator reproduced the assembly, bindings, benchmark, verifier and linked static counts of all eight builds. 273 dense checks and 73,731 timing rows passed. Seven digest groups matched the earlier joint record. The private measurements, source and restore notes are under `C:/Users/peter/.codex/artifacts/permute_conv/decode37-peach-3ljiSKta`. All 431 manifest entries, 99 Git files and 15 inherited files matched before clearing remote scratch.
