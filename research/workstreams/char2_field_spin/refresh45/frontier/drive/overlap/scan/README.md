# Three-block inner scan for the 43.8% encoder

[encode_inner](inner.h) keeps [encode_mixed](../README.md)'s producer, plan, field, rate, map and buffer sizes. The [distance statement](../../../README.md#map-and-distance) concerns the ideal setup distribution. Benchmark seeds are fixtures.

## End-to-end results

Peach CPU 2, Ryzen 7950X, 4.5 GHz limit, GCC 15.2, one thread. The raw encoder reads 16 MiB and emits 32 MiB at K = 2²⁰. Timings include both cosets, carry and final store fence. They exclude setup, allocation, input generation, checks and PCS. The matched parent and candidate share buffers and payloads. All runs were serial.

| Run | Mode | Parent ms | New ms | New p95 ms | Calls below 3.75 ms |
|---|---|---:|---:|---:|---:|
| Five seeds | Repeated | 4.016 | 3.723 | 3.757 | 295 / 320 |
| Five seeds | Alternating | 4.014 | 3.722 | 3.761 | 285 / 320 |
| Fresh process | Repeated | 4.021 | 3.720 | 3.780 | 170 / 192 |
| Fresh process | Alternating | 4.022 | 3.722 | 3.776 | 171 / 192 |
| Unused seeds | Repeated | 4.031 | 3.726 | 3.816 | 153 / 192 |
| Unused seeds | Alternating | 4.045 | 3.728 | 3.801 | 146 / 192 |

[validate.cpp](validate.cpp) tests both orders, with eight warmups and 32 measured calls per implementation per order and seed. Repeated mode runs a block per implementation. Alternating mode switches every call. Times are medians of the block medians. The p95 uses nearest rank on individual calls. The five-seed repeated block medians ranged from 3.709 to 3.731 ms. The maximum individual repeated call across the three runs was 4.495 ms. The target holds for typical throughput. The p95 remains above target in every run.

On every seed the dense reference checked a full encode using guard pages and read-only plan arrays and input. Byte comparisons against the previous encoder covered random, zero and singleton inputs at both ends and either side of the midpoint. Timed calls checked the final tag. The first five seeds were 113, 271, 577, 997 and 1523. The repeat used 577, 271 and 113. Seeds 2017, 3301 and 4099 were held out until the final executable was frozen.

## Scheduling model

At 4.5 GHz the target allows 16.09 cycles per original record. A producer near 7.32 leaves 8.77 for the scan before overhead. One scan packet emits 128 records, equivalent to 64 original records across the two cosets, giving roughly 561 cycles per packet. Each packet has 128 route decodes feeding 32 initial 16-byte loads and 96 dependent inserts, 161 GFNI operations, 128 lane shuffles and 32 streaming stores. The scalar decode, dependent load and four-lane assembly chain are good candidates to overlap with independent arithmetic. The initial s1 diagnostic measured 9.52 cycles per input, 7.96 with scratch reads collapsed onto one address, 9.23 with a repeated route packet and 14.16 without prefetches. These altered workloads only diagnose costs.

[gen.py](gen.py) emits fixed assembly. The 16 state vectors live in zmm0–15. The parent used eight butterfly temporaries and kept two blocks ready. The new schedule processes four butterfly pairs at once in zmm16–19. Three four-vector slots in zmm20–31 hold 48 incoming records. This consumes the 32-register budget. A fourth full block would leave no butterfly workspace.

* While emitting block b, start loading b+2 into the retired slot of b−1. Ternary XORs let the state temporarily hold output intermediates. Move the new state back before recycling the current slot for the first diagonal on the preceding block.
* Apply the first inverse butterfly level as each state pair becomes ready. Do the second level when both adjacent pairs are ready. After the remaining transform and layout change, finish the last two forward levels and second diagonal eight vectors at a time.
* During refresh, alternate the first two gathers of the next packet and then assemble the third. Start at slot 56 and space groups by 24 original instruction positions. Hint route data three packets ahead and keys two ahead. Start 32 scratch hints at position 130 with spacing 11. The final pass moves 30 groups of four scalar index loads one instruction earlier without crossing packet or register reuse boundaries. Keep the original region seam and final speculative-read clamp.

Backwards liveness over the packet body gives mean 24.81 → 26.10 architectural vector registers and peak 32 → 32. Static instruction count before the loop tail rises from 1043 to 1046. Linked disassembly shows three integer saves and restores and three stack argument reads, with no calls or vector spills.

## Hardware counters

[profile_inner.cpp](profile_inner.cpp) alternates full encodes on three seeds, with 11 measured calls per seed per group. Values are medians per original record. Stall events overlap.

| Phase | Cycles | Instructions | Loads | FP register stalls | FP scheduler stalls | Load queue stalls |
|---|---:|---:|---:|---:|---:|---:|
| Parent producer | 7.318 | 14.000 | 4.536 | 0.792 | 3.428 | 0.035 |
| New producer | 7.321 | 14.000 | 4.535 | 0.801 | 3.423 | 0.035 |
| Parent scan | 9.505 | 16.348 | 7.701 | 1.899 | 2.931 | 1.131 |
| New scan | 8.566 | 16.395 | 8.239 | 2.015 | 1.891 | 1.217 |

The trade is more live values and load pressure for fewer scheduler stalls. The 0.939 cycle saving corresponds to about 0.22 ms at 4.5 GHz. The matched wall saving of 0.293 ms includes a slower parent than its historical 3.931 ms. Relative to that earlier measurement the improvement is about 5.3%.

The first release c1 measured 3.758 ms repeated. Aligned selector experiments gave no consistent gain. The second release c2 looked good in sweeps but measured 3.857 ms repeated and 4.179 ms on repeat. In the s27 padding sweep, simultaneous timing and counters on non-reference variants found 837 calls at or below 4 ms and 59 above. Median scan cycles were 8.63 and 10.34 respectively. Back-end slots rose from 31.36 to 42.08 while front-end slots fell from 3.06 to 2.66. The cause remains open. The final c3 uses the same instruction multiset as c2 with earlier index decoding. Recheck sensitivity to link placement and collect load queue and cache events on the same slow calls before relying on tail latency.

## Reproduction

Copy this folder's sources into empty Peach scratch along with mixed.h and emit_mix.py from [overlap](../), emit438.py, fast438.h, stats.py and confirm.py from [drive](../../), emit16.py, measure.cpp, packed16.h and dense.h from [frontier](../../../), guard.sh, field.h and oracle.h from [native](../../../../native/) and counters.h from [roof](../../../../../transfer37/roof/). Run serially under the shared locks.

~~~bash
bash validate.sh c3 113 271 577 997 1523
bash repeat_inner.sh
bash held.sh
~~~

For standalone use generate drive.S, final.S and scan.S by redirecting stdout from python3 -B emit438.py, python3 -B emit_mix.py and python3 -B gen.py release in order. Link these, define WIDTH=128 and REGIONS=512 and use raw::encode_inner with the parent's disjoint aligned buffers. The profiling and sweep code stays outside the encoder.

The [off-host manifest](C:/Users/peter/.codex/artifacts/permute_conv/inner438-peach-zYwDVJpu/result.sha256) has SHA256 8a0eb24e2ea8fc73107636bfef0a5d34bbb4dca2adf0bdf04c3f5606ab048936. The 296 files total 2,845,407 bytes. Source snapshots, arguments, logs, host configuration, inspection and hashes are preserved. Regenerate assembly, includes and executables from source. Sweeps s2, s3, s5 and s22 stopped before a successful build and contributed no timings. Early sweep liveness diagnostics are superseded by the final generator. The verifier checks 295 hashes, regenerates 24 sweep assemblies, the parent kernels and all three candidate assemblies, and reproduces the timing and final counter summaries. Peach scratch was removed after verification.

~~~powershell
if ((Get-PSDrive C).Free -lt 21GB) { throw 'Storage guard' }
python -B verify.py C:/Users/peter/.codex/artifacts/permute_conv/inner438-peach-zYwDVJpu
~~~
