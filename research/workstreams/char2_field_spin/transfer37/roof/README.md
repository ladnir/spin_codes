# GF256 forward encoding on Peach, from the circuit to the machine

Can one core encode 2^20 input records in 3 ms without changing the map? At 4.5 GHz the budget is **12.875 cycles per input**, or 6,592 cycles per 512 inputs. The full assembly build used 15.60 cycles per input on seed 113. The arithmetic and shuffle issue model needs 7.06. There is no evidence here that the circuit has exhausted the vector ALUs.

For a practical PCS improvement, start with the assembly inner on cached scratch at 2^17 and 2^18. Keep streaming the final output. The full assembly rewrite buys little on the large standalone test. All changes are research kernels. The pinned construction, setup distribution and distance argument are unchanged. These tests establish agreement on the inputs checked and give no new distance guarantee.

## What the core can do

Peach is a Ryzen 9 7950X. Runs used logical CPU 2, boost disabled, a 4.5 GHz limit, GCC 15.2, GNU assembler and non-multiplexed per-thread user counters. Elapsed ns and core cycles were measured separately. The 4.5 GHz conversion below is a nominal projection. Use the measured wall times for decisions.

AMD describes the two 256-bit halves of Zen 4 AVX-512 execution in [Figure 4](https://www.amd.com/content/dam/amd/en/documents/products/epyc/4th-gen-amd-epyc-processor-architecture-whitepaper.pdf#page=9). The dispatch and execution assumptions follow the [LLVM Zen 4 scheduling description](https://raw.githubusercontent.com/llvm/llvm-project/llvmorg-21.1.8/llvm/lib/Target/X86/X86ScheduleZnver4.td). The FP01 and FP12 assignments in the [affine](https://uops.info/html-instr/VGF2P8AFFINEQB_ZMM_ZMM_ZMM_I8.html) and [byte shuffle](https://uops.info/html-instr/VPSHUFB_ZMM_ZMM_ZMM.html) measurements motivated a shared resource test. The numbers below are our own measurements on Peach.

The binary SPIN probe driver and counters are reused in micro.cpp and counters.h. micro.py emits seven trials of about two million instructions per test, using 24 rotating destinations or a single dependent chain. The table reports medians. The chain follows a register operand, even when the other operand comes from memory.

| 512-bit instruction | Independent cycles/op | Chain latency |
|---|---:|---:|
| GF2P8AFFINEQB, register or m64 broadcast | 1.00 | 3 |
| GF2P8MULB | 1.00 | 3 |
| XOR | 0.50 | 1 |
| Ternary XOR | 0.62 | 1 |
| Shuffle 128-bit lanes | 1.00 | 4 |
| Shuffle bytes | 1.00 | 2 |
| Insert from m128 | 1.00 | 1 on the vector chain |
| Broadcast dword from L1 | 0.50 | |
| Aligned L1 load / cached store | 1.07 / 2.00 | |

The core sustains 64 byte-field products per cycle or 128 byte XORs per cycle. At nominal frequency those are 288 and 576 billion byte operations per second respectively. They share execution hardware. Alternating affine and variable multiplication took 1.00 cycles/instruction. Alternating affine and XOR took 0.50. Alternating affine and byte shuffle took 0.667. Alternating insert and byte shuffle took 1.00. One GF operation needs at least three independent chains to sustain its throughput in isolation.

## Work for a fixed circuit

A record has 16 bytes. Each ZMM holds four records. A tile of 512 input records produces 1,024 outputs. The outer processes four adjacent groups together, through two cosets with offsets 0 and 32. Each coset has four rows of 32 ZMMs. One inner epoch emits 64 records, so 16 epochs consume a tile. The outer completes its streaming stores before the inner starts.

* The first four FFT levels have 512 butterflies. The zero subtree removes 120 products and their low XORs. That leaves 392 fixed affine products and 904 binary XORs. The final level is fused into the mixer. Its 128 products and 256 XORs include four multiplications by zero because the j loop uses a variable coefficient.
* The 64 Toeplitz columns each take three two-by-two products, each using three multiplications. Each column uses nine expanded keys and 15 binary XORs before fusion. The hand kernel uses seven binary and four ternary XORs per column. Two columns together use 18 data registers, four packed-key registers, six expanded keys and four shuffle controls.
* The scan needs 13 affine products for emission, 13 for transpose feedback and 20 for the striped refresh. Two diagonals add eight variable products. The scalar reference forms feedback from routed X. The hand kernel does the same, using the identity that the feedback map annihilates the emitted state contribution. The scan keeps four state registers across all 256 regions.

These counts describe this factorization. A different factorization of the same linear map could change them. census.py parses the original v5 disassembly and model.py parses the linked hand kernels. The compiler reference executable matched the earlier SHA-256 byte for byte. Counts cover hot loop bodies only. Explicit operand traffic includes scratch, stack and constants, and excludes instruction fetch, call stack mechanics and setup. Read these columns as instruction demand, never as DRAM bytes.

| Body | Affine | Mul | XOR | Ternary | Shuffle + insert | Load B | Store B |
|---|---:|---:|---:|---:|---:|---:|---:|
| v5 outer / 512 inputs | 392 | 704 | 1200 | 704 | 576 | 74560 | 60928 |
| asm outer / 512 inputs | 392 | 704 | 1224 | 448 | 576 | 36032 | 32768 |
| v5 inner / 64 outputs | 46 | 8 | 70 | 42 | 76 | 3192 | 1536 |
| asm inner / 64 outputs | 46 | 8 | 100 | 13 | 76 | 1760 | 1024 |

Count each XOR, ternary, GF operation and shuffle or insert once in V. Let G count both kinds of GF operations, P shuffles and inserts, A memory addresses including hints, D instructions and L,S operand bytes. The optimistic cycles per body are the maximum of

    V/2, G, P, 2(G+P)/3, A/3, (D-1)/6, L/64, S/32, carried recurrence.

The shared term assumes the GF and shuffle types can use three of four half-width pipes in aggregate. It is inactive in both final bodies. Dispatch is a screen with one assumed fusion, excluding extra macro-ops. Broadcasts, moves and masks have no separate vector charge. The load/store figures are L1 ceilings. Neither this simplification nor the mixed probes establish that the maxima can all be reached at once.

| Cycles | Vector | GF | Shuffle | Address | Load | Store | Maximum |
|---|---:|---:|---:|---:|---:|---:|---:|
| v5 outer | 1788 | 1096 | 576 | 888 | 1165 | 1904 | 1904 |
| asm outer | 1672 | 1096 | 576 | 445 | 563 | 1024 | 1672 |
| v5 inner | 121 | 54 | 76 | 70 | 49.9 | 48 | 121 |
| asm inner | 121.5 | 54 | 76 | 59 | 27.5 | 32 | 121.5 |

The scan recurrence was screened for the hand assembly. The v5 row gives resource terms only. The hand issue total is 1,672 + 16 × 121.5 = 3,616 cycles per tile, or **1.646 ms**. The v5 estimate is 1.748 ms. At 3 ms the circuit would use 55% of ideal vector capacity, including about 30% of the shared GF throughput. At 3.657 ms it uses about 45% of ideal vector capacity. The percentages do not measure free slots that a scheduler can necessarily recover.

## What has to be live

The fixed offset-32 dataflow has paths from every input vector to each final mixed output. This statement uses the unspecialized graph even for key values that happen to be zero. Suppose each of its 128 input ZMMs is read once, there is no reuse of the other coset, and no final output has been written. At the cut just after the last explicit load the machine must distinguish 128 vectors of input information. The transform is invertible because the butterflies are invertible and the plan rejects singular Toeplitz matrices. With 32 ZMMs and no other data registers at least 96 vector equivalents (6 KiB) must live outside them. The cut just before a folded last load gives 95. This argument permits external storage, and does not apply to rereading sources, early partial writes or another circuit. One 8 KiB tile per coset suffices.

The prefix strides are 16, 8, 4 and 2, so even and odd positions are independent. prefix.S loads 16 values of one parity, works in registers, and writes each once. It reserves eight product registers and at most seven resident matrices. The last level uses broadcast operands. At a butterfly write u = x XOR c·y and v = y XOR u. When v is the low input at the next level, defer its XOR and consume y, u and the new product in one ternary instruction. Four such edges at each of three boundaries across 16 parities remove 192 instructions. For the fixed prefix graph with outputs materialized, disallowing recomputation and allowing only contractions of single-use XOR edges, these are all available contractions. Each computed low also feeds its high, and a high that becomes the next high has both a multiply and an XOR consumer.

### Dense parity optimum

For the offset-32 parity, frontier.py builds the 32-product, 52-logic directed acyclic graph. The longest path has length 20. All 16 inputs are ready at time zero. Up to two operations issue per cycle with at most one GF operation. Initially only GF operations can issue. With latency three there are at least three empty slots in the first three cycles. The bound is ceil((84 + 3)/2) = **44 cycles**. An independent replay of the constructed schedule verifies dependency times and physical register reuse, including destructive ternaries. It attains 44. This is an exact result for one isolated parity with free matrix access. Adjacent parities can hide the three startup bubbles.

generate.py varies equal-height ties, emits every distinct peak found that fits alongside seven pinned matrices, and measures the resulting code. The full hand kernel keeps its explicit register map. The isolated loop includes 16 loads and 16 stores, eight networks per call, 4,096 calls per sample, 15 samples. Synthetic matrices exercise the instruction schedule. The end-to-end comparisons use the actual keys.

| Schedule | Data registers | Resident matrices | Arithmetic model | Hot cycles/parity |
|---|---:|---:|---:|---:|
| Hand | 24 | 7 | 44 lower bound | 53.42 |
| Generated | 21 | 7 | 44 | 55.51 |
| Generated | 22 | 7 | 44 | 54.54 |
| Generated | 23 | 7 | 44 | 55.51 |
| Generated | 24 | 7 | 44 | 55.88 |
| Generated | 25 | 7 | 44 | 54.38 |

The hand result is 21% over the isolated ALU bound. Register pressure alone does not predict the ranking. The separate two-column mixer has 22 products, 30 logic and 18 shuffles, giving a 35-cycle issue screen. At contiguous stride its hot cached and streaming times were 45.60 and 80.11 cycles. The latter repeatedly streams the same small destination and is sensitive to store service. Production strides differ.

### Inner width and carried state

The compiler scan has eight stack stores and eleven stack reads per epoch. The assembly uses z0–3 for state, z4–7 for feedback, z8–11 and z18–21 as alternating payload buffers, z12–17 for products and emission, z22–30 for fixed matrices and z31 for the byte selector. The refresh reuses dead slots. Assembly uses 32 live ZMMs at peak with zero vector stack accesses. The 16-bit route stores 2i and each address uses scale 8. Index reads, payload loads and prefetch remain.

schedule.py reads the assembled loop and preserves read-after-write, anti-dependence and output-dependence edges on the fixed register map. It keeps the hint burst ahead of the body and preserves streaming store order. Eighteen list schedules vary critical-path and source-order priorities. The dispatch heuristic assumes load hits and does not simulate the Zen 4 reorder buffer. The resulting large scan costs were about 7.55–7.65 cycles per input versus 7.60 by hand. There is no clear win.

With register renaming and ready memory operands the assembly state recurrence stabilizes at 47 cycles over 65 repetitions. This agrees with five affine, fourteen XOR, three lane-shuffle and two variable multiply latencies. It is below the resource screen. abstract.py independently schedules the ALU graph over 40 epochs, preserving the four carried state dependencies. It permits two ops per cycle, at most one GF and one shuffle, and at most three combined GF/shuffle issues across consecutive cycles. It counts inserts as dependent on the previous vector. Loads, broadcasts, stores and their register lifetimes are free. It counts live arithmetic results by last use. Exact physical assignment and destructive-operand constraints are relaxed here.

| Cap on live SSA results | Constructed cycles per epoch |
|---|---:|
| 22 | 130.125 |
| 25 | 126.150 |
| 28 | 123.075 |
| 32 | 122.075 |
| 40 | 121.500 |

The 40-result witness reaches the 243/2 issue bound in the relaxed model. The 22-result witness is within 7.1%. It does not prove a 22-register machine implementation, nor is 40 a minimum. Actual hot scan with streaming scratch took 6.148 cycles per input, or 197 per epoch. Large scan took 241.5. Allocation and resource scheduling explain only part of the gap.

## Separating arithmetic and memory

| Reference | Projected or measured ms for 2^20 inputs |
|---|---:|
| Hand loop issue screen | 1.646 |
| Rotating independent vector operations | 1.802 |
| Repeated 2^13 stage costs projected linearly | 2.672 |
| Contiguous service test with one read per useful byte | 2.757 |
| Measured full hand kernel | 3.657 |

These are separate experiments with overlapping costs. The independent replay uses the hand vector order and 24 rotating destinations, retaining inserts, key broadcasts and folded affine operands. It measured 1,900 cycles per outer tile and 128.7 per scan epoch. It omits ordinary payload, matrix and index loads, stores and mask merges. The repeated small case measures eight outer calls followed by eight inner calls, amortizing counter reads. It includes real streaming stores. Neither experiment predicts large-buffer service.

One idealized pass touches 16 MiB input, 4.5 MiB outer keys, 32 MiB scratch writes, 32 MiB scratch reads, 4 MiB route, 1 MiB refresh and 32 MiB output. That totals 121.5 MiB excluding padding, assuming input reuse across cosets. The actual prefix reads the input twice. stream.cpp transfers this useful volume contiguously with streaming stores, no arithmetic and no scatter. Median service was 46.2 GB/s over 41 samples. Three milliseconds requires 42.5 GB/s of useful traffic, **92% of that reference**. These are effective rates, not measured DRAM bandwidth. Caching, overlap and the second input read change the physical traffic.

The address-preserving replay in final.py removes register arithmetic while keeping memory operands, route chains, inserts, hints and fences. Its large scan took 12.01 cycles per input versus 7.55 with computation. Removing arithmetic changes when memory requests issue, how far ahead hints run and how much pressure they put on queues. A model taking the maximum of the replay and compute times would overpredict this case. No such fitted bandwidth bound is used.

Two experiments isolate ordering effects.

* With interspersed prefetch hints the assembly scan took 17.84 cycles per input. Grouping the same 16 hints at the start of the epoch brought it to 7.71 in the follow-up. The corresponding compiler controls were 8.20 and 8.17. The code layout also changed.
* The hand prefix originally pulled the next products' operands first. At 2^20 the outer cost 10.79 cycles per input. Reading each parity in ascending address order and moving the first product wave after the reads brought it to 7.95. Other tested lookaheads were slower. The order is selected by train.py, not by directly compiling the pilot sources.

At 2^20 the full assembly build cut retired instructions per input from roughly 25.90 to 21.41. Yet the outer physical FP register token stall fraction rose from 17.6% to 29.1%, and the scheduler token stall fraction rose from 2.8% to 38.8%. Inner register stalls rose from 30.0% to 35.0%, while scheduler stalls fell from 30.4% to 21.3%. These raw events (0x20ae and 0x40ae, described by perf list on Peach) can overlap. They measure dispatch pressure. They do not partition execution time or identify the waiting operand. Eliminating stack traffic can still leave many physical registers tied up behind pending loads.

## Timing validation

ID 0 uses the previous streaming v5 control with word offsets and tile 32. ID 4 uses cached scratch, tile 4 and the original record-index inner. IDs 5 and 9 replace their respective inner loops with assembly. ID 8 uses full assembly with streaming scratch. ID 10 uses full assembly with cached scratch. All stream the final output. The following comparisons were fixed before the second timing run. Seed 271 was used earlier for correctness. Only its timing was held out. Both seeds use the same CPU and the same synthetic input.

| Mode | Existing control | Candidate | Seed 113 ms | Seed 271 ms |
|---|---|---|---:|---:|
| Standalone 2^20 | 0 | 8 | 3.688 → 3.657 | 3.705 → 3.664 |
| 256 planes of 2^17 | 4 | 9 | 110.61 → 105.42 | 109.98 → 105.45 |
| 128 planes of 2^18 | 4 | 10 | 109.66 → 105.78 | 110.01 → 105.39 |
| 64 planes of 2^19 | 0 | 10 | 123.61 → 123.75 | 123.70 → 123.91 |
| 32 planes of 2^20 | 0 | 5 | 121.76 → 116.82 | 119.90 → 116.82 |

Seed 271 also gave 105.30 ms with ID 9 at 2^18. There is little reason to introduce a new outer on that evidence. At 2^20 standalone the prior campaign already reached 3.653 ms. The current 1% paired gain falls within variation between builds. For large fresh planes, ID 5 reproduces the earlier 116.70 ms, with less change to the kernel. None of these timings includes PCS hashing or opening.

Each fresh sample streams 512 MiB of disjoint inputs into 1 GiB of retained outputs, reusing scratch across planes and allocations across sweeps. Standalone uses the original non-temporal input producer outside the timer. Plan setup, conversion of route offsets, allocation, comparisons and hashing are excluded. Medians of pass medians follow three warmups per variant. Seed 113 uses five passes of 53 large standalone calls and three passes of seven matrix sweeps. Seed 271 uses six passes of 61 calls and four passes of seven sweeps. The runner reverses and rotates order. The 313 dense checks and 39,976 individual timing records include repeated controls, exploratory variants and stage replays. The replays receive no correctness credit. verify.py checks coverage, full output hashes across variants and the known archived hashes where available. Each dense run compares bytes against the independent scalar reference and checks both prefix entry points separately.

## Reproduction and next experiment

From a clean repository with the pinned git object, run `bash research/workstreams/char2_field_spin/transfer37/roof/repeat.sh` on a quiet matching Linux host. It creates a private scratch directory, builds the original control from revision f0656bf4b8807ee942fb04fe41d064578b642fe6, runs the suites serially and emits reports. It needs AVX-512, GFNI, GCC 15, binutils, Python 3, access to the raw counters, CPU 2 and at least 20 GiB free. Preserve the scratch results off-host and verify them before cleanup. The archive includes selected generated sources and build hashes. Regenerate binaries, generated probe assembly and disassembly from the scripts. See roof.in and hold.in for the timing matrices. Group 2 times whole encodes, 4 splits the stages for FP pressure, 6 measures cache fills. In split rows the elapsed ns field covers both stages. Use the phase-specific cycle field for each stage.

The next target is the lifetime of the 32 MiB intermediate at 2^20. Test a half-size scratch buffer with one coset produced and consumed at a time. Preserve the carried state, route and refresh order. Compare against ID 5 and measure the added second input sweep, scratch residency and FP stalls separately. Earlier half-scratch tests also changed the arithmetic schedule, so they did not isolate this choice. Keep the 3 ms target open until we have a better service model or a faster schedule.
