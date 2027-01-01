# Interleaving the 43.8% producer on Peach

The new [encode_mixed](mixed.h) takes the [parent encoder's](../README.md) exact 4096-group plan, scratch and output buffers. It retains the same field, rate, map and scan assembly. At K = 2²⁰ the five-seed median was 3.931 ms, down from 4.239 ms. It uses the same 16 KiB FFT workspace and 16 MiB scratch. The [distance result](../../README.md#map-and-distance) is still for the ideal setup distribution. Timed seeds are fixtures.

## Full encoder

Peach CPU 2, Ryzen 7950X, 4.5 GHz limit, GCC 15.2 with -O3 -march=znver4. Single-threaded serial runs encode 16 MiB to 32 MiB and include the final output fence. Allocation, setup, input generation, correctness checks and PCS work are excluded. Both paths share one plan and the same input, scratch and output arrays.

| Workload | Parent ms | Mixed ms | Mixed p95 ms | Calls under 4 ms |
|---|---:|---:|---:|---:|
| Repeated, five seeds | 4.239 | 3.931 | 3.981 | 312 / 320 |
| Alternating, five seeds | 4.249 | 3.923 | 3.965 | 314 / 320 |
| Repeated, fresh process | 4.236 | 3.934 | 3.972 | 187 / 192 |
| Alternating, fresh process | 4.242 | 3.921 | 3.957 | 190 / 192 |

[check.cpp](check.cpp) uses 113, 271, 577, 997 and 1523, then 577, 271 and 113 on repeat. Each mode runs in both orders. Repeated mode runs a block of calls to one implementation before switching. Alternating mode switches every call. Each seed and order contributes a median over 32 calls after eight warmups per implementation. Table times are medians of these block medians. The p95 is the nearest-rank percentile of the pooled new timings. The five-seed repeated block medians ranged from 3.923 to 3.955 ms. The longest individual repeated call took 4.104 ms. Sub-4 ms is a measured throughput result, with limited headroom.

The independent dense oracle checked each seed with read-only setup and input buffers and guard pages on both sides of each array. Whole-output comparisons with the previous encoder cover a random input, zero, first and last singletons, and both sides of the central input boundary. Timed calls check the final record tag against the previous encoder for each payload.

## Isolation and pressure model

[split.cpp](split.cpp) runs each stage alone and both together. It uses the actual input stream for the FFT, one precomputed hot FFT tile for terminal replay, the normal key stream and the full scratch destination. The diagnostic hot controls reuse keys or redirect stores to a small area. Reported cycles per input combine the equally weighted coset medians, normalized to the K original records across both passes.

| Diagnostic | First coset | Second coset | Mean |
|---|---:|---:|---:|
| Parent producer | 8.794 | 8.634 | 8.714 |
| FFT alone | 2.851 | 2.807 | 2.829 |
| Terminal alone | 5.407 | 5.310 | 5.359 |
| Terminal, hot keys | 4.985 | 4.938 | 4.962 |
| Terminal, hot destination | 4.920 | 4.914 | 4.917 |
| Terminal, both hot | 4.880 | 4.856 | 4.868 |

Isolating the stages changes cache reuse. Their sum is a diagnostic estimate, and the hot controls do not predict independent savings. The terminal stage showed about 2.87 FP scheduler stall cycles per input even on its own. Earlier FFT work can occupy some of those slots.

Each 16 KiB tile has eight FFT rows of 32 ZMM vectors. One terminal step consumes a column of eight vectors. Four steps free 32 vectors, enough for a new FFT row. The first interleaved prototypes alternated two 16 KiB tiles. The selected schedule, i128_12_1, reuses one. Treat it as an 8 × 8 matrix of four-vector blocks. After consuming a column of blocks, write a new row into that column. The next call exchanges the two strides. The pair of calls restores the original orientation without a separate transpose. The first column drains before any overwrite. The final FFT row finishes after the last column has been read.

The original FFT owns all 32 registers at peak, with logical slot 31 in its output tile between stages. The original terminal body needs up to 20 registers including constants. After the first 16 FFT leaves have been stored, the remaining 134 or 131 instructions use only zmm16–31. [emit_mix.py](emit_mix.py) limits the overlapping terminal step to zmm0–7 for data, zmm8–11 for constants and zmm12–15 for temporary products. It serializes pairs of key expansions and reuses the transpose temporaries. The generator checks both register sets and interleaves the FFT suffix over 128 terminal instruction slots. Subsequent terminal steps return to the wider schedule. FFT input hints are 6144 bytes ahead. The producer requests write ownership one 512-byte batch ahead. Linked inspection found no calls, pushes, pops or stack accesses in the four new assembly routines.

## Counter comparison

[profile_mix.cpp](profile_mix.cpp) measures phases of full encodes, alternating the two paths. Medians pool three seeds and eleven measured calls per seed per event group. Stall events overlap. Counts are per original input record.

| Phase | Cycles | Instructions | FP register stalls | FP scheduler stalls | Load queue stalls |
|---|---:|---:|---:|---:|---:|
| Parent producer | 8.680 | 13.940 | 1.790 | 3.548 | 0.455 |
| Mixed producer | 7.229 | 14.000 | 0.790 | 3.387 | 0.031 |
| Parent scan | 9.426 | 16.348 | 1.869 | 2.957 | 1.075 |
| Mixed scan | 9.436 | 16.348 | 1.875 | 2.956 | 1.084 |

The measured producer saving was 1.451 cycles per input. FP register and load queue stalls fell most. The FP scheduler signal changed less than anticipated. The unchanged scan now accounts for about 57% of the phase cycles. The next experiment should vary route and key lookahead in the scan with this producer fixed, tracking the occasional slower scan seen in exploratory runs.

## Reproduction

Copy the sources from this folder together with the following files into empty scratch on Peach.

* From [drive](../) use emit438.py, fast438.h, stats.py and confirm.py.
* From [frontier](../../) use emit16.py, measure.cpp, packed16.h and dense.h.
* From [native](../../../native/) use guard.sh, field.h and oracle.h.
* From [roof](../../../../transfer37/roof/) use counters.h.

Run these scripts serially. Each uses the shared benchmark locks.

~~~bash
bash isolate.sh
bash check.sh c2 113 271 577 997 1523
bash repeat.sh
~~~

To build the new path alone, generate drive.S with python3 -B emit438.py, then final.S with python3 -B emit_mix.py, redirecting stdout to each file. Link both, include mixed.h, define WIDTH=128 and REGIONS=512 and call raw::encode_mixed. Use the same validated plan and disjoint 64-byte aligned buffers as the parent. For exploratory runs, gen.py and trial.cpp are separate from the release generator. After isolate.sh a sample sweep is bash go.sh sweep 15 1 "113 271 577" ref w128_10_1 i128_12_1.

The [off-host manifest](C:/Users/peter/.codex/artifacts/permute_conv/mix438-peach-NOV1nmn2/result.sha256) has SHA256 ba2c1bd33a29a60a8e141643010d7113911a9e76416072324421fafb3b0fc7ca. The 137 files total 775,837 bytes. They include source snapshots, host details, sweep arguments, logs, hashes and the assembly inspection. Regenerate includes, assembly, objects and executables from source. Sweep b3 failed a whole-output check because a shortened terminal loop let an insertion index exceed its length. The generator now clamps that index. The first release build c1 stopped at an assertion that incorrectly required the cross-factor register on the low branch. Neither failed run contributed timings. The 11 sweep assemblies, both parent assemblies, release assembly and summaries were reproduced off-host. Remote scratch was removed.

~~~powershell
if ((Get-PSDrive C).Free -lt 21GB) { throw 'Storage guard' }
python -B verify.py C:/Users/peter/.codex/artifacts/permute_conv/mix438-peach-NOV1nmn2
~~~
