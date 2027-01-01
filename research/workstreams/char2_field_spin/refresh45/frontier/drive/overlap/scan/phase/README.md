# Reducing long scans and producer stalls on Peach

[encode_phase](phase.h) uses the [previous encoder](../README.md)'s plan, field, map, rate, 16 KiB FFT tile and 16 MiB scratch. It changes the assembly schedule. The [43.8% distance result](../../../../README.md#map-and-distance) concerns the ideal setup distribution. Benchmark seeds are fixtures.

**3.642 ms repeated on five seeds.** The 3.600 ms target remains 42 µs away, about 0.18 cycles per input at 4.5 GHz. No individual candidate call in the release timing runs cleared it.

## Full forward encoder

Peach Ryzen 7950X, CPU 2, 4.5 GHz limit, one thread, GCC 15.2 with -O3 -march=znver4. K = 2²⁰. Times include both cosets, carry, and the output fence. The encoder reads 16 MiB and emits 32 MiB. Setup, allocation, input generation, checks and PCS work are excluded. All benchmarks ran serially.

| Run | Mode | Previous ms | New ms | New p95 ms | New calls over 3.9 ms |
|---|---|---:|---:|---:|---:|
| Five seeds | Repeated | 3.753 | 3.642 | 3.681 | 3 / 320 |
| Five seeds | Alternating | 3.740 | 3.645 | 3.681 | 1 / 320 |
| Fresh process | Repeated | 4.131 | 3.638 | 3.676 | 1 / 192 |
| Fresh process | Alternating | 3.744 | 3.642 | 4.061 | 36 / 192 |
| New seeds | Repeated | 3.734 | 3.638 | 3.679 | 0 / 192 |
| New seeds | Alternating | 3.734 | 3.640 | 3.669 | 0 / 192 |

[checkphase.cpp](checkphase.cpp) uses identical buffers, setup and inputs, with both orders. Each block contains eight warmups and 32 timed calls per implementation. The table gives medians of block medians and nearest-rank p95 across individual calls. Repeated mode runs one implementation at a time, alternating mode switches each call. The original seeds were 113, 271, 577, 997 and 1523. The repeat used 577, 271 and 113. Seeds 3571, 5011 and 6211 were held out until the release binary was fixed. A slow parent run exaggerates the apparent gain on repeat. The new five-seed median is 2.2% faster than the previous 3.723 ms historical result.

Every seed passed the dense oracle with guarded buffers, plus full output comparisons against encode_inner for random, zero and singleton inputs at both ends and on either side of the midpoint. Each timed call checked the final tag. The worst alternating block median for the new encoder was 4.029 ms. Long calls remain possible.

## What changed on slow calls

[diagnose.sh](diagnose.sh) times each call with producer and scan counters in the same invocation. It covers 14 placements of the penultimate scan schedule and the previous release on seed 113. [slow.py](slow.py) splits at 9.5 scan cycles per original input, between the two clusters. Each row below uses a separate pinned event group, 240 calls per group. The counts overlap.

| Median scan event per input | Normal | Slow |
|---|---:|---:|
| FP register stalls | 1.996 | 3.770 |
| FP scheduler stalls | 1.870 | 1.796 |
| Load queue stalls | 1.203 | 1.359 |
| No retirement | 4.990 | 6.764 |
| L1 data misses missing L2 | 0.052 | 0.115 |
| Demand DRAM fills | 0.0002 | 0.0098 |
| Instructions | 16.395 | 16.395 |

In the FP event group, scan cycles rose from 8.64 to 10.31 and producer cycles from 7.29 to 7.36. The data fit delayed loads holding physical registers until retirement. They do not identify a unique hardware mechanism. Changing placement alone gave inconsistent results across processes.

[paired.sh](paired.sh) moved route and key T0 hints from three and two packets ahead to six each. Slow calls fell from 194 to 106 out of 600, with no large gain in ordinary scan cycles. [isolate.sh](isolate.sh) also tested repeated data and altered index streams. These deliberately map-changing controls disable output comparison and are excluded from performance claims.

The selected [scan](spread.py) spaces the four route and eight refresh T0 hints by 20 instruction positions, then adds T1 hints for both streams five packets farther ahead. The original 32 scratch hints remain. [placement.sh](placement.sh) and [attribute.sh](attribute.sh) use the new producer throughout, fix the same 16 scan entry addresses in each link and check each arm against the reference. They collect counters and timings on the same calls, including counter read overhead.

| Schedule | Slow scans | Share |
|---|---:|---:|
| Original hints | 391 / 768 | 50.9% |
| Spaced T0 only | 189 / 512 | 36.9% |
| Spaced plus route T1 | 20 / 512 | 3.9% |
| Spaced plus key T1 | 38 / 512 | 7.4% |
| Spaced plus both T1 | 5 / 768 | 0.7% |

These are stress tests at selected addresses, with correlated calls in blocks. The fractions do not estimate production incidence. Both extra streams helped, and the combination was strongest.

## Producer tradeoffs

[tune.py](tune.py) keeps the in-place FFT and terminal overlap. The original FFT used zmm31 as a temporary and repeatedly stored and reloaded its logical value. The release reloads that value once into zmm8 after the first 16 outputs retire. The overlapping high branch takes its cross factor from memory until zmm8 is restored. The narrow terminal occupies the other 15 low registers. The upper half and zmm8 hold the remaining FFT. In wide iterations, zmm24–31 hold eight byte selectors. Four outputs at a time use aligned VPERMB key reads, with products in zmm16–23 and byte-swapped samples in zmm12–15. The eight PREFETCHW instructions request the next tile's stores at 15-instruction intervals. Linked inspection found no vector spills or calls.

[counter.cpp](counter.cpp) measures both full paths in alternating order with three seeds, 11 measured repetitions per seed per event group. Counts are per original record.

| Phase | Cycles | Instructions | FP register stalls | FP scheduler stalls | Load queue stalls | Store queue stalls |
|---|---:|---:|---:|---:|---:|---:|
| Previous producer | 7.253 | 14.000 | 0.726 | 3.454 | 0.033 | 0.321 |
| New producer | 6.928 | 13.660 | 0.922 | 3.095 | 0.101 | 0.070 |
| Previous scan | 8.624 | 16.395 | 2.009 | 1.872 | 1.273 | 0.000 |
| New scan | 8.557 | 16.582 | 1.952 | 1.797 | 1.217 | 0.000 |

The measured 0.392 cycle reduction corresponds to about 91 µs. Further sweeps varied FFT traversal, parked half the FFT to overlap two terminal steps, moved key permutations earlier, pre-expanded terminal multipliers, varied input and ownership hints, and pipelined the next terminal loads. The last change reduced scheduler pressure but increased register stalls. None produced a convincing further gain. Sweeps b1–b3 failed correctness checks during development of register 8 reuse and the parked half's register mapping. They contributed no timings.

Next test a different scratch layout that reduces the scan's random load footprint while preserving the external map. Compare both ordinary cycles and the slow fraction across matched placements. The practical gap to 3.6 ms is small enough that even a modest change in scan locality matters.

## Reproduction and evidence

Copy the sources here plus gen.py, trial.cpp and inner.h from [scan](../), emit_mix.py and mixed.h from [overlap](../../), emit438.py, fast438.h, stats.py and confirm.py from [drive](../../../), emit16.py, measure.cpp, dense.h and packed16.h from [frontier](../../../../), field.h, oracle.h and guard.sh from [native](../../../../../native/), and counters.h from [roof](../../../../../../transfer37/roof/) to empty Peach scratch. Run serially. Run placement and attribution once in fresh scratch because they append logs.

~~~bash
bash diagnose.sh
bash isolate.sh
bash isolate.sh shifted
bash paired.sh
bash bench.sh c1 keep_perm_w4_s15 0_20_3_2_0_8
bash repeat.sh
bash placement.sh
bash attribute.sh
~~~

For standalone use redirect stdout from each command below. Link drive.S, final.S, scan.S, phase.S and spread.S, define WIDTH=128 and REGIONS=512, and call raw::encode_phase with the previous aligned, disjoint buffers.

~~~bash
python3 -B emit438.py >drive.S
python3 -B emit_mix.py >final.S
python3 -B gen.py release >scan.S
python3 -B tune.py release keep_perm_w4_s15 >phase.S
python3 -B spread.py release 0_20_3_2_0_8 >spread.S
~~~

The [off-host manifest](C:/Users/peter/.codex/artifacts/permute_conv/phase438-peach-wREja76Z/result.sha256) has SHA256 ecd09679e04ade5923a8f13bc1d7221412319bedc8f7dcca9314047a7a4d7583. The 276 files total 3,187,335 bytes including the manifest. Preserved sources, host configuration, scripts, arguments, logs, ABI inspection and hashes support rebuilding the generated includes, assembly and binaries. Remote scratch was removed after verification. [verify.py](verify.py) checks all hashes and local sources, regenerates the parent, diagnostic, 18 sweep and release assemblies in memory, checks the current and archived release generators agree, and replays the summaries.

~~~powershell
if ((Get-PSDrive C).Free -lt 21GB) { throw 'Storage guard' }
python -B verify.py C:/Users/peter/.codex/artifacts/permute_conv/phase438-peach-wREja76Z
~~~
