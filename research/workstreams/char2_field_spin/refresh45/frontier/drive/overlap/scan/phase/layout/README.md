# Rotating scratch lines for the 43.8% encoder

[encode_rotated](rotated.h) reached **3.504 ms** on five seeds and **3.523 ms** on five unseen seeds on Peach. The scratch layout changes with its packed route offsets. The external map, rate, 16 MiB scratch, 4 MiB index, 16 KiB FFT workspace and output order match [encode_phase](../README.md). The [distance statement](../../../../../README.md#map-and-distance) applies to the ideal setup distribution. Timing seeds are fixtures.

## Full encoder

Ryzen 7950X, CPU 2, 4.5 GHz limit, single thread, GCC 15.2, -O3 -march=znver4. At K = 2²⁰ the raw encoder reads 16 MiB and emits 32 MiB. Timings cover both cosets, carry and the final output fence. They exclude planning, allocation, input generation, checks and PCS processing.

| Run | Mode | Parent ms | Rotated ms | Rotated p95 ms | Below 3.6 ms |
|---|---|---:|---:|---:|---:|
| Five seeds | Repeated | 3.683 | 3.504 | 3.579 | 316 / 320 |
| Five seeds | Alternating | 3.637 | 3.512 | 3.593 | 308 / 320 |
| Fresh process | Repeated | 3.738 | 3.511 | 3.576 | 191 / 192 |
| Fresh process | Alternating | 3.635 | 3.516 | 3.583 | 188 / 192 |
| Unseen seeds | Repeated | 3.690 | 3.523 | 3.570 | 317 / 320 |
| Unseen seeds | Alternating | 3.645 | 3.525 | 3.582 | 312 / 320 |

[verify_layout.cpp](verify_layout.cpp) runs both orders, with eight warmups and 32 timed calls per seed, implementation, order and mode. Repeated mode runs blocks of one implementation. Alternating switches each call. As in the parent, times are medians of block medians. Percentiles use nearest rank across individual calls. Five-seed repeated block medians ranged from 3.497 to 3.567 ms. The longest individual call across all six rows took 3.806 ms. The matched parent had intermittent long blocks, so the alternating comparison and the prior 3.642 ms result provide useful checks on the size of the win.

Initial seeds were 113, 271, 577, 997 and 1523. Repeat used 577, 271 and 113. The fixed release then ran on 7103, 8111, 9257, 10007 and 12101. Every seed passed checks on every packed index, the guarded dense oracle, and whole-output comparisons against encode_phase on random, zero and singleton inputs at both ends and around the midpoint. Timed calls check the last tag. Separate indices let both implementations run on identical data with shared scratch and output.

## Why rotate

Each coset has 256 regions of 4,096 records. A 512 KiB slab covers eight adjacent regions. Let r be the region number within the slab, g the routed group, b = floor(g/4) and lane = g mod 4. Four records occupy one 64-byte line. The previous line within the slab was 8b + r. On Peach, L1D has 64 sets and eight ways. Advancing b by one adds eight to the set index. A region uses only eight sets, with 128 lines competing for eight ways in each.

The new mapping is

~~~text
stripe = floor(b / 128)
slot   = (r + 3 * stripe) mod 8
line   = 8 * b + slot
index  = 8 * line + 2 * lane
~~~

Each of the eight stripes covers 128 producer blocks. Multiplication by three permutes the eight slot numbers. A given region now has 16 lines in each of the 64 sets. For each b the eight values of r still map bijectively onto the same contiguous eight lines. The byte address is slab base plus eight times the 16-bit index. The largest index is 65,534. No new per-record address arithmetic is required in the scan.

[locality.cpp](locality.cpp) replays the logical routes of three seeds through an eight-way LRU model, tracking only scratch accesses. It omits prefetches, competing data, physical scheduling and hardware replacement details. Modeled hit rates were 4.69% for the parent, 37.49% for rotation and 37.51% for a fully contiguous region. These are estimates, separate from the measured counters.

[emit_layout.py](emit_layout.py) emits four producer functions with one set of instructions for all rotations. At entry, r8 advances to slot zero and seven signed displacements are computed in r11–r15, rbp and rbx. The six callee-saved registers are saved and restored once per tile. Linked inspection found no vector spills or nested calls. The last two blocks both use rotation five, constant in rot_end. The scan changes the demand base only at slab seams. The next region's scratch hints advance by three lines modulo eight every four packets. The original route and key hint schedule stays in place.

## Hardware evidence

[profile_layout.cpp](profile_layout.cpp) alternates full encodes on three seeds with 11 measured calls per seed and counter group. Medians are normalized per original input. The stall signals overlap.

| Phase | Cycles | Instructions | L2 fills | Load queue stalls | FP register stalls | FP scheduler stalls |
|---|---:|---:|---:|---:|---:|---:|
| Parent producer | 6.996 | 13.660 | 2.302 | 0.100 | 1.113 | 3.016 |
| Rotated producer | 7.030 | 13.715 | 2.343 | 0.103 | 1.052 | 3.041 |
| Parent scan | 8.561 | 16.582 | 2.238 | 1.214 | 1.934 | 1.821 |
| Rotated scan | 8.092 | 16.670 | 1.816 | 0.799 | 1.746 | 2.135 |

The scan saved 0.469 cycles per input at a producer cost of 0.034. The net 0.435 corresponds to about 0.10 ms at 4.5 GHz. [positions.sh](positions.sh) tested 16 matched scan entry offsets, in both orders, with the respective producers. Seed 113 contributed 48 measurements per offset per arm. Rotation won at all 16 offsets. Median scan cycles fell from 8.604 to 8.046 and scans over 9.5 cycles fell from 47/768 to 0/768. The rotated position medians ranged from 8.008 to 8.090. This stress test cannot rule out slow calls at other placements.

## Alternatives and next step

The single-seed layout screens included counter reads inside the timer. Contiguous regions with 32 padding lines (s3) reached 7.94 scan cycles but cost 9.98 producer cycles. Four-region slabs with five-line stride and 24 padding lines (s6) came close at 3.603 ms with about 20 MiB scratch. Specializing a different assembly body per rotation worked (s7–s9). Computing the seven offsets once per tile kept the code smaller and generally reduced producer cost. In s10, rotations by three and seven every 128 blocks were close. Three was selected before the release checks.

The s2 and s5 generators stopped at a scratch-size assertion before timing. The s7 schedules with spans 64 and 128 initially advanced hints on the wrong packet. The demand map was correct. The generator was corrected for s8 onward and the release uses the corrected boundary. For the next performance pass, measure the cost of the producer's 32 concurrent output streams and ownership hints with this layout fixed. The model now gives nearly the same L1 hit rate as contiguous storage.

## Reproduction

In empty scratch on Peach, combine these sources with the following parent files.

* From [phase](../) use phase.h, tune.py and spread.py.
* From [scan](../../) use gen.py, trial.cpp and inner.h.
* From [overlap](../../../) use emit_mix.py and mixed.h.
* From [drive](../../../../) use emit438.py, fast438.h, stats.py and confirm.py.
* From [frontier](../../../../../) use emit16.py, measure.cpp, packed16.h and dense.h.
* From [native](../../../../../../native/) use guard.sh, field.h and oracle.h.
* From [roof](../../../../../../../transfer37/roof/) use counters.h.

Run these serially. Use a fresh directory for the placement test because it appends logs.

~~~bash
bash setup.sh
bash release.sh c1
bash repeat_layout.sh
bash positions.sh
python3 -B summary.py
~~~

For standalone builds, run setup.sh and redirect python3 -B emit_layout.py release to rotated.S. Link the parent objects and rotated.S with WIDTH=128 and REGIONS=512. Construct raw::Rotated16 from the same table, key, route and caller-owned workspace arrays as Packed16 at 4096 groups. Use raw::encode_rotated and disjoint 64-byte aligned buffers. The additional packing pass runs once at setup. Keep a separate index buffer if retaining an active parent plan.

The [off-host manifest](C:/Users/peter/.codex/artifacts/permute_conv/layout438-peach-SffARcmI/result.sha256) has SHA256 52479763e222c11365bd7d03c0357b76af58f6a952c8bf92f217ca8f4376261a. The 142 files total 1,306,821 bytes including the manifest. They include source snapshots, host details, arguments, logs, model results, code offsets and assembly inspection. Regenerate assembly, includes, objects and executables from source. [verify.py](verify.py) checks the hashes and local sources, regenerates parent kernels, eight sweep assemblies, both placement assemblies and the release in memory, and reproduces the timing and counter summaries. Peach scratch was removed after verification.

~~~powershell
if ((Get-PSDrive C).Free -lt 21GB) { throw 'Storage guard' }
python -B verify.py C:/Users/peter/.codex/artifacts/permute_conv/layout438-peach-SffARcmI
~~~
