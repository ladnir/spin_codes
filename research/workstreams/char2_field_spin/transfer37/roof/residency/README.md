# Scratch and route residency on Peach

**Prioritize scratch delivery and the timing of route loads together.** The 2^20 [joint ID 3](../joint/README.md) inner took 6.31 cycles/input after the real outer. Giving the scan both scratch and indices immediately before use reduced the measured scan portion to about 5.78 in a four-row diagnostic. That excludes the cost of the warming reads. A separate pass over the route table before scanning lost time overall. No faster encoder is claimed here.

## Controlled full scan

Each run consumes all 256 regions and produces 32 MiB of output in the original order. [emit.py](emit.py) changes the region loop to load four pointers from a descriptor, including the original next-region scratch hint target. The 4,807 linked bytes from the first steady hint through the peeled epoch's output advance matched the old assembly in all three probe binaries. The state starts at zero once per scan. Between timed sections four ZMMs of state are stored and restored. There is a fence per section. The uninterrupted original kernel provides a separate control.

Scratch (S), 16-bit route indices (R) and refresh coefficients (F) occupy 128, 16 and 4 KiB per region, respectively. Across the full plane they occupy 32, 4 and 1 MiB before scratch padding. The core has 1 MiB of private L2 and its CCD has 32 MiB of shared L3. All figures below use cycles or events per original 16-byte input. Read PMU groups separately. The queue and register stall counters can overlap each other and other work.

### Original data after the actual outer

The most relevant factorial experiment is [after.sh](after.sh). Each trial produces a fresh input, runs the real outer, then consumes the full, unchanged scratch, route and refresh streams. Before each timed four-region section, it explicitly reads one vector per selected cache line in S, R, F order. This manipulates locality without guaranteeing a specific cache level. The scan, state transfer and per-section timing overhead are measured. The warming reads and their fence are excluded. A mask of zero has the same section boundaries. Every output was checked against the original full scan.

| Warmed just before use | Scan cycles, group 3 | Load queue stalls | Scan cycles, group 6 | DRAM source fills |
|---|---:|---:|---:|---:|
| None | 6.365 | 2.108 | 6.364 | 0.002971 |
| S | 6.019 | 1.897 | 6.023 | 0.003996 |
| R | 6.331 | 2.089 | 6.323 | 0.003222 |
| S + R | 5.785 | 1.779 | 5.782 | 0.000225 |
| F | 6.724 | 2.295 | 6.705 | 0.005547 |
| S + F | 6.014 | 1.891 | 6.027 | 0.003938 |
| R + F | 6.332 | 2.055 | 6.331 | 0.002706 |
| S + R + F | 5.777 | 1.765 | 5.778 | 0.000004 |

Using group 3, S alone saves 0.346 and R alone saves 0.034, while S + R saves 0.580. The extra 0.200 is an interaction. Equivalently, with S warm, R is worth 0.235. The drop in load queue stalls is 0.329. L2 source fills on the separate group 6 runs stay close to 1.73 lines/input (1.729 to 1.736). The timing and source of fills matter even when their count changes little. PMU counts on the measured sections omit any fills completed during preparation. The F-only result drifted down over the run, so it is weak evidence for a penalty. The incremental benefit of F once S and R are warm is consistently small.

[window.sh](window.sh) repeated the experiment with a longer warmup. The last two columns give the median of within-seed differences from group 3. Other cells are medians over seeds.

| Rows | Active S + R + F | No touch | S | R | S + R | All | R added to S | F added to S + R |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 296 KiB | 6.380 | 5.859 | 6.233 | 5.809 | 5.793 | 0.050 | 0.014 |
| 4 | 592 KiB | 6.288 | 6.032 | 6.284 | 5.792 | 5.785 | 0.239 | 0.007 |
| 8 | 1,184 KiB | 6.508 | 6.430 | 6.304 | 5.898 | 5.886 | 0.529 | 0.018 |

The unprepared controls are noisy. The four-row no-touch result ranged from 6.276 to 6.553 across seeds, while S + R ranged from 5.790 to 5.801. With eight rows the combined working set exceeds L2. The change in the marginal value of R rules out a unique additive split of the original 0.7 cycles. In particular, the measured 0.58 is a within-harness improvement, not an amount to subtract from 6.31. Section boundaries interrupt natural overlap.

### Exact uninterrupted kernel and charged preparation

[steady.cpp](steady.cpp) times the original producer, any explicit reads of entire streams, and the original inner separately. Three passes of 65 calls per condition, using the last 33 for steady state. The group 6 control went from 6.350 in the first four calls to 6.313. Short transitions from repeated scan-only workloads to the full encoder in the main matrix were slower still (6.93), making them poor steady controls.

| Whole streams read before scan | Extra read cycles | Inner | Total including outer |
|---|---:|---:|---:|
| None | 0.0002 | 6.313 | 11.990 |
| S | 3.062 | 6.340 | 15.101 |
| R | 0.155 | 6.310 | 12.144 |
| F | 0.039 | 6.300 | 12.018 |
| R + F | 0.197 | 6.300 | 12.177 |
| S + R + F | 3.272 | 6.300 | 15.281 |
| 4 MiB unrelated control | 0.203 | 6.332 | 12.223 |

Touching the table once cannot keep every upcoming row nearby as the scratch scan progresses. Even reducing the DRAM source fill count from 0.00274 to 0.00167 with all streams pre-read saves little scan time. This argues against buying locality with a separate full pass.

## Continuous reuse controls

[probe.cpp](probe.cpp) also supports a single continuous scan with independent physical row reuse. There are no internal state saves in this mode. Reusing four rows changes the logical inputs in the natural-data experiment. A second factorial repeats the same four logical rows in every arm, with private copies at distinct addresses for large footprints. All eight arms of that experiment have byte-identical output. Each diagnostic is checked against the original kernel applied to fully expanded arrays. Neither repeated-input case is an encoder candidate.

| S rows | R rows | F rows | Natural cycles | Matched logical bytes | Natural DRAM fills |
|---:|---:|---:|---:|---:|---:|
| 256 | 256 | 256 | 6.438 | 6.491 | 0.006180 |
| 256 | 4 | 256 | 5.935 | 5.971 | 0.000688 |
| 4 | 256 | 256 | 5.643 | 5.645 | 0.000002 |
| 4 | 4 | 256 | 5.581 | 5.584 | 0.000000 |
| 4 | 4 | 4 | 5.560 | 5.555 | 0.000000 |

Group 6, with the original uninterrupted scan at 6.326 on the same replay. The 5.56 result shows that eliminating state resets alone does not erase the earlier small-footprint result. With F at full size, the sweep from 128 to 224 scratch rows increased the full-route time from 5.871 to 6.270, against 5.828 to 5.845 with four route rows. At 256 scratch rows the route effect is 0.48 cycles in that sweep. This is consistent with pressure near shared cache capacity. After the real outer, scratch stores stream and the starting cache state differs. The route-only improvement from repeated scans does not transfer directly.

The exact-data section test without rerunning the outer also reached 5.637 for four rows with all three streams warmed versus 6.543 unprepared (group 3). With the actual outer and otherwise similar sections the prepared result was 5.777. The producer history, working set and the measurement boundaries explain why a cache-resident replay is an optimistic proxy.

## Next experiment

Keep the unchanged full scan and target delivery two to four rows at a time. Test advancing the two existing route hints in concert with the scratch stream, including a phase offset between them. The current hints look one epoch ahead for indices and one region ahead for scratch. Preserve valid last-region addresses, account for any additional instructions, and charge both stages. A useful first gate is a sustained inner below 6.1 and a win on full fresh planes. Even an inner at 5.78 with the measured 5.68 outer implies about 2.67 ms at 4.5 GHz. Reaching 2.5 ms still needs savings elsewhere.

## Audit and reproduction

Peach Ryzen 9 7950X, CPU 2, nominal 4.5 GHz, GCC 15.2. Serial trials with pinned per-thread groups and multiplexing checks. Seeds 271, 577 and 1297. Summary cells use medians over trials, passes and seeds in that order. Group 3 measures load, store and retire queue stalls, group 4 FP register, FP scheduler and integer register stalls, and group 6 core fills attributed to DRAM, L2 and CCX. The main matrix used four passes and three warmups. The after and window comparisons used 3 × 21 after 12 warmups and 2 × 17 after 24 warmups respectively. No statistical independence is assumed between calls.

[report.py](report.py) and [steady_report.py](steady_report.py) checked 43,940 timing rows. In the result files the three row counts are S, R, F and the touch mask bits are 1, 2 and 4 respectively. The delta lines give paired total savings, average marginal contributions over all six orderings, and standalone savings. The window savings lines give S, R, S + R, R after S, S after R, F after both, and all three. Do not add marginal values from different windows or medians.

[repeat.sh](repeat.sh) takes the prior joint and outer archives in that order with REPO pointing at the Git clone. It was syntax checked and the constituent steps ran separately. The off-host record and recovery instructions are in `C:/Users/peter/.codex/artifacts/permute_conv/res37-peach-U3Buesvg`. All 49 record entries, 99 pinned source hashes, 12 inherited dependencies and all three historical dense digests matched before remote cleanup.
