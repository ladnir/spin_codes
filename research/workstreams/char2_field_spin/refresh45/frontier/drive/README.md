# 43.8% forward encoder on Peach

The [interleaved producer](overlap/README.md) subsequently measured 3.931 ms against 4.239 ms for this version in the same executable, preserving the map and workspace sizes.

At K = 2²⁰ the selected kernel encoded 16 MiB to 32 MiB in 4.248 ms. The previous carry3 kernel took 5.423 ms on the same buffers. Both consume the same packed plan. [The existing distance argument](../README.md#map-and-distance) applies unchanged under its ideal setup assumptions. Benchmark seeds are correctness fixtures and have no individual distance certificate.

## Measurements

Peach CPU 2, Ryzen 7950X with a 4.5 GHz cap, GCC 15.2, -O3 -march=znver4. All runs were serial. Each timed call includes both cosets, a zero initial state and the final streaming-store fence. Setup, allocation, input generation, checking and PCS work are outside the timer.

| Workload | Parent ms | New ms | Time saved |
|---|---:|---:|---:|
| Repeated, five seeds | 5.423 | 4.248 | 21.7% |
| Alternating kernels, five seeds | 5.400 | 4.242 | 21.4% |
| Repeated, three-seed repeat | 5.415 | 4.234 | 21.8% |
| Alternating, three-seed repeat | 5.394 | 4.238 | 21.4% |

[confirm.cpp](confirm.cpp) tests seeds 113, 271, 577, 997 and 1523 and reverses the order of the two implementations. Per order and seed it uses 32 measured calls per implementation after eight warmups. Each table entry is the median of the resulting block medians. The ten new repeated medians ranged from 4.241 to 4.281 ms. The second process repeated seeds 577, 271 and 113. Alternation here switches implementations of one map on shared buffers. The earlier four-way comparison switched independent encoder plans.

The separately rerun [37% control](../../native/control.cpp) measured 2.886, 2.895 and 2.895 ms. The new encoder took about 1.47× its median. This comparison uses separate executables. The direct before/after comparison above shares the executable and the data. The 45% path was left alone.

## Schedule

* [emit438.py](emit438.py) generates four explicitly allocated AVX-512/GFNI routines. The FFT reads the first butterfly directly from the input, recurses down one subtree at a time, stores completed leaves immediately and issues T0 hints 6 KiB ahead. One FFT value uses the last vector of the existing 16 KiB workspace, freeing zmm31 as the multiply temporary.
* The producer fetches scratch for writing six groups of four source words ahead. For a root y = a + bu of y²+y=x in the quadratic tower, b²+b=0. Thus b is zero or one. Taking the absolute byte trace in a²+a+0x20 b=x gives b=Tr(x). In the AES basis Tr(x) is bit 5 XOR bit 7. The bit is constant across 32 consecutive aligned nodes. The two specialized loops either omit the cross product or use the common factor (0x20,1). The selector reads b from the existing table.
* The scan uses VPERMB to select key bytes directly from memory. The final three expansions of each 512-byte packet key table use 16-byte broadcasts and lane shuffles to keep every load in bounds. The route is prefetched one packet ahead, keys two packets ahead. Hints for all 32 scratch lines of the next region are spread through the refresh.
* The first two local blocks of the next packet load during the current refresh. The 16 state registers and eight temporary registers leave zmm24–31 for eight independent insert chains. The second diagonal borrows zmm22–23 for the selectors after H. The assembly carries state across 256 regions in one invocation per coset. At a region boundary the next gather takes its base from the advanced prefetch pointer. At the final packet it rereads valid entries and discards the unused vectors. The carry alone crosses the coset boundary.
* The two-coset driver [fast438.h](fast438.h) uses the same input, output, 16 MiB scratch, 16 MiB coefficient arrays and 4 MiB route. No extra padding or layout conversion is required. The FFT and emitter use no stack. The scan saves three general-purpose registers outside the loop. There are no spills or calls in the hot loops.

## Stage counters

[profile.cpp](profile.cpp) reads grouped hardware counters around the two phases, alternating the old and new code. Figures are medians per 128-bit input record, pooled over three seeds and eleven measured calls per event group. The reported stall events can overlap. The two phase medians come from a separate instrumented pass.

| Stage | Cycles | FP register stalls | Load queue stalls | FP scheduler stalls | Instructions |
|---|---:|---:|---:|---:|---:|
| Parent producer | 11.342 | 4.090 | 0.521 | 2.993 | 13.656 |
| New producer | 8.667 | 1.761 | 0.461 | 3.566 | 13.940 |
| Parent scan | 11.863 | 2.393 | 2.642 | 3.308 | 16.419 |
| New scan | 9.730 | 2.227 | 1.116 | 2.850 | 16.348 |

Combined instruction count increased slightly. Earlier input loads helped the producer even with more instructions. The scan hid latency by overlapping gathers with the refresh. A 4 ms encode at 4.5 GHz would allow 17.17 cycles per input, about 1.23 below the measured phase sum. Next isolate the FFT and terminal butterfly in the producer, then test interleaving their work to reduce the remaining scheduler stalls. The data do not establish a throughput floor.

## Experiments and verification

[gen.py](gen.py) and [drive.cpp](drive.cpp) are the tuning harness. The separate release generator only emits the selected schedule. Sweep labels describe the experiments in the preserved folders. Each folder records its own arguments, source snapshots, host and available results.

* a1–a8 tried scratch tiling, streaming stores, two-byte coefficients, direct permutations, recursive FFTs and aligned selectors. Compact keys lost time during expansion. a2 and a7 failed comparisons because of temporary register conflicts. a5 stopped in generation. These supplied no performance evidence.
* a9–a15 tuned the FFT hint distance, specialized both root cases and moved scratch prefetches into H. The FFT traversal that lost initially improved after the input-prefetch change. a9 logged literal backslash-n separators on timing rows, corrected in a10. No release results depend on that parser.
* a16–a23 widened overlap to eight gather chains, tested the bounded key loads, and varied hint spacing and FFT scheduling. Some tuning-only permutations read into deliberately padded tables. The release uses exact lengths. The first release kept a call per region and measured 4.367 ms against 5.583 ms. These results are in release1.
* a24–a27 tested further producer variants, gather spacing and crossing region boundaries in registers. The selected final schedule uses 54 instruction slots between gather chunks. The hand-written generator places the first scratch hint seven schedule slots earlier than the exploratory fused version. The final timings use the actual release generator.

The primary checks use read-only input and setup buffers and inaccessible pages at both ends of the arrays. The independent dense oracle compares every output on a full random input per seed. Six additional whole-output comparisons per seed cover dense data, zero, first and last records, and two central boundary records. The timed passes compare final record tags for all measured inputs. The instrumented path also compares a full output for each seed and counter group.

## Reproduction

Copy this folder's source, [parent kernel inputs](../) (emit16.py, measure.cpp, packed16.h, dense.h), [field.h, oracle.h and guard.sh](../../native/), and [counters.h](../../../transfer37/roof/counters.h) into one empty Peach scratch directory. The scripts use the shared benchmark locks and CPU affinity. Run serially.

~~~bash
bash confirm.sh
bash profile.sh
~~~

For use without the harness, generate drive.S with Python -B emit438.py redirected to that file. Build with REGIONS=512 and WIDTH=128 and include fast438.h. Call raw::encode438 with the validated raw::Packed16 plan for 4096 groups, disjoint 64-byte aligned input, scratch and output. There is no dependency on the old assembly in this path.

The [off-host manifest](C:/Users/peter/.codex/artifacts/permute_conv/fast438-peach-f1Nwy3IK/result.sha256) has SHA256 feb90fb5ae81adc1c75f9830bc1254cab89da98a347f5c0da240e73b3f3a42f5. The evidence directory contains 262 files totaling 2,183,978 bytes. It retains source, logs, configurations, hashes and the linked stack inspection. Regenerate assembly, includes, objects and executables from source. The separate 37% control reuses the inherited archive entries and pinned Git subtree listed in [verify438.py](verify438.py). On the original Windows checkout run from this folder.

~~~powershell
if ((Get-PSDrive C).Free -lt 21GB) { throw 'Storage guard' }
python -B verify438.py C:/Users/peter/.codex/artifacts/permute_conv/fast438-peach-f1Nwy3IK
~~~

The replay checks 261 manifest entries, the 16 inherited dependencies and 99 Git source entries. Both release assemblies, all 26 generated tuning assemblies and the reported statistics reproduced off-host. Remote scratch was removed.
