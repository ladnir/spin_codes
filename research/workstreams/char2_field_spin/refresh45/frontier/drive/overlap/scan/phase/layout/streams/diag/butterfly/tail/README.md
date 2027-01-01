# 43.8% raw encoder on Peach, individual-call variability

**Decision.** Keep `encode_refresh` as the reference. `raw::encode_quick` in
`quick.h` is a faster median option with the same scan and encoding map.
The 3.4 ms p95 target remains open. All times here include both cosets and
the final store fence. Setup, input generation, validation and allocation
are outside the timer. These are single-thread raw encoder measurements.

## Timer-only confirmation

Ryzen 9 7950X, CPU 2, 4.5 GHz cap, GCC 15.2, znver4, 128-bit records,
2^20 inputs, 16 MiB scratch, 32 MiB output, 512 regions. One benchmark
at a time under guard.sh. Each seed has both call orders, eight warmups
and 32 recorded calls per implementation and order in each mode.
Pooled individual calls, nearest-rank p95, no trimming. Calls share plans
and are correlated. The block medians printed by confirm.py are a separate
statistic.

| Mode | Calls each | Parent median / p95 ms | Folded median / p95 ms | Folded under 3.4 |
|---|---:|---:|---:|---:|
| Repeated blocks | 832 | 3.4036 / 3.4558 | 3.3771 / 3.4812 | 608 |
| Alternating calls | 832 | 3.4113 / 3.4867 | 3.3798 / 3.4521 | 641 |

Folded p95 in repeated / alternating mode was 3.433 / 3.435 ms in c1,
3.504 / 3.490 in repeat and 3.462 / 3.438 in unseen. See summary.stats
and details.stats. Alternating calls balance temporal drift better, while
repeated blocks reflect standalone use. Neither justifies a general p95 win.

## Attribution

The old butterfly c1/pmc profiler compared 32 MiB of output against a second
buffer after each implementation at rep 0. Both rep 0 and rep 1 of the
fast implementation followed a comparison. Those were all 60 of 330 fast
calls over 3.65 ms. The s1 controlled comparison every eighth call gave
medians of 4.629, 3.551 and 3.461 ms starting at the affected call.
That experiment uses a fixed input. Other measurements move full checks
before warmup and check an output tag after each timing.

trace.cpp and probe.cpp split each call at producer 0, scan 0, producer 1
and scan 1. Each sample reads a pinned group of user cycles and three events.
The timing residual includes roughly 11–12 us of reads and setup per call.
Group 9 times the ordinary entry with no reads inside the timer. The release
comparison above uses no perf counters. Never subtract an average overhead
from a measured p95. Group 7 in s1 is the deliberate comparison experiment.

| Run | Timer-only p95 ms | Instrumented calls | Extra producer us | Extra scan us |
|---|---:|---:|---:|---:|
| s1 parent | 3.4422 | 1,728 | 34.7 | 39.8 |
| s10 folded, fresh buffers | 3.4441 | 1,024 | 168.3 | 23.4 |
| s11 folded, reused buffers | 3.5038 | 1,024 | 124.0 | 37.6 |
| s13 folded, same seed and buffers | 3.3753 | 2,048 | 38.7 | 34.2 |
| s14 folded, mixed seeds, reused | 3.3898 | 1,024 | 107.7 | 14.6 |
| s15 folded, mixed seeds, fresh | 3.4048 | 1,024 | 67.5 | 23.3 |

Extra time compares means of the slowest ~5% and quickest half of the
**same instrumented calls**. Timer-only samples are separate blocks. Group
and seed blocks can see different conditions. Even s14 had a 5.112 ms
timer-only maximum. s13–15 share a binary, s10–11 use the earlier probe.

* In s1, 42 of 69 instrumented calls around ranks 93–97% had an involuntary
  switch. Only 2 of 41 did in s10. Some ordinary jitter is consistent with
  scheduling. User cycles at the nominal cap do not account for kernel time,
  descheduling or frequency changes. No switch filtering was applied.
* In s10 group 0, comparing the quickest half and slowest decile by wall
  time, median producer cycles per input rose from 6.613 to 7.172 and
  producer store-queue stalls from 0.098 to 0.663. Scan cycles rose from
  7.675 to 7.752 and scan load-queue stalls from 0.341 to 0.345.
  These are dispatch stall events per original input. They overlap and
  cannot be added as disjoint cycles. The scan includes routed reads, math
  and output stores. These counters do not isolate individual load PCs.
* In s15 group 0, producer store stalls correlated with producer cycles
  at r = 0.948 across 512 calls. Scan load stalls vs scan cycles gave
  r = 0.216. In group 1, producer CCX fills rose from 0.016 to 0.046
  and DRAM fills from 0.063 to 0.074 per input. In s14, large producer
  stalls also occurred without an increase in total DRAM fills. Event
  groups beyond cycles were measured on different calls. The dominant
  symptom in the unstable blocks is producer backpressure. Its cause
  remains unresolved.

## Experiments

* fold.py m7_t7_r4 schedules the high subtree before clobbering the low
  source and folds deferred XORs into VPTERNLOGD with truth table 0x96.
  It also fuses terminal pairs and moves four nonzero-coset affine updates.
  The parked register is reused. Median retired producer instructions
  per input went from 13.6315 in s1 to 13.1315 in s13. The scratch layout,
  rotation, refresh butterfly and routed scan are unchanged. c1/abi shows
  only integer saves and stack arguments at the assembly entry points.
  Guarded dense reference checks, route offsets, full-output random,
  zero, singleton and boundary cases passed. This is differential testing.
* s3–6, s8–9 and s12 are screens with different timing boundaries and dummy
  switch fields. s2 stopped at a generator assertion before benchmarking.
  s12 showed no clear benefit from T1 lead 3 vs 2. Write prefetch lost.
* s15 showed reduced huge-page coverage in three slow allocations.
  s16 used smaps and forced 4 MiB of one buffer onto ordinary pages,
  reversing treatment order across seeds. Fully promoted p95 was 3.468 ms.
  Small pages on scratch raised scan load stalls from 0.372 to 0.420,
  yet p95 was 3.431 ms. Splitting input or producer keys cost more.
  Promotion and refaults can change physical placement. Coverage alone
  does not explain the producer stalls. One shared input/outer VMA
  prevents finer attribution of the missing pages in that original block.
* s17/s18 rotated the order of separate buffers, a combined aligned arena
  and cache-line offsets within that arena. Aligned p95 went from 3.542 to
  3.483 and 3.581 to 3.559 ms respectively, but its median regressed in
  s18. With offsets, median scan cycles rose from 8.01 to 9.74 and from
  7.72 to 9.35. The diagnostic arena keeps the original buffers alive.
  None of these placement changes is in quick.h.

**Next experiment.** Keep the plan, stack alignment, buffer addresses and
binary fixed. Interleave repetitions that refault just scratch, just input,
or neither, with promotion and full checks before warmup. Compare store
queue, CCX fills and demand reads on the same calls. Test fewer concurrent
producer streams only if the slowdown follows scratch. A reliable p95
needs roughly 50–80 us more margin on the pooled timings.

## Reproduction

Evidence outside Git on this workstation is in
`C:/Users/peter/.codex/artifacts/permute_conv/tail438-peach-zoR13BmS`.
The manifest SHA-256 is `3a5da6ec6e49823c55a49d580edb05248e06950e32f5ecc9a4529bb519d36f93`.
From this source folder run `python -B verify.py <evidence-directory>`.
It verifies all 211 entries, source identity, regenerated assembly,
and timing summaries without creating a build tree. Older butterfly PMC
comparison data is in `C:/Users/peter/.codex/artifacts/permute_conv/bfly438-peach-DLCug3oO/c1/pmc`.

For a new run copy the flat source files from the evidence root to an
empty private Linux work directory. Regenerate assembly, objects and
executables there. Keep the evidence directory read-only. Run serially.

```sh
bash init_tail.sh
bash trace.sh s1 48 901234579 113 271 577 997 1523 113
python3 -B analyze.py s1/log
python3 -B events.py s1/log
bash release.sh c1 m7_t7_r4
bash repeat.sh c1
python3 -B summary.py
bash probe.sh s13 -64 901209 113 113 113 113 113 113 113 113
bash probe.sh s14 -32 901209 30631 31237 32869 34039 35117 113 271 577
bash probe.sh s15 32 901209 30631 31237 32869 34039 35117 113 271 577
bash page.sh s16 20 9019 113 271 577 997
bash arena.sh s17 24 909 113 271 577 997 1523 30631
bash arena.sh s18 24 909 35117 34039 32869 31237 30631 577
```

The original s14/s15 and s18 reused the preceding executable under
guard.sh. For historical s10/s11 use their saved probe.cpp and args.
For screens restore the corresponding source snapshot and pass the seeds
between the group number and ref as one quoted argument to sweep.sh.
Use each snapshot's event table. In s13 onward group 0 records store
queue, load queue and L1D misses missing L2, group 1 records store queue,
CCX and DRAM fills, group 2 records store queue, instructions and demand
DRAM. The older group definitions are in trace.cpp. The raw rows contain
block ID, seed, group, repetition, wall ns, involuntary switches and minor
faults, then four tuples of phase ns, cycles and three event counts.
