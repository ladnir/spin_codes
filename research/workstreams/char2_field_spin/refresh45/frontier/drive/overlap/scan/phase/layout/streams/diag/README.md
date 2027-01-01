# Diagonal key expansion in the 43.8% scan

[encode_diag](diag.h) measured **3.452 ms** against **3.480 ms** for [encode_batched](../README.md) on Peach. Five held-out seeds gave **3.447 ms** against **3.483 ms**. Use c2 for this schedule. It missed 3.4 ms. Both paths use the same 32-stream producer, Rotated16 plan, 16 MiB scratch, 4 MiB route table, 16 KiB producer tile and output order. The original rate-half [map and distance statement](../../../../../../../README.md#map-and-distance) applies under its original setup assumptions. The timing seeds are fixtures.

## Standalone encoder

One Ryzen 7950X thread on CPU 2, 4.5 GHz cap, GCC 15.2 with -O3 -march=znver4. The timer covers both cosets and the final output fence at K = 2²⁰, with 16 MiB input and 32 MiB output. Planning, allocation, filling, checks and PCS processing are excluded. All tests ran serially.

| Trial | Order | Batched ms | Diagonal ms | Diagonal p95 ms |
|---|---|---:|---:|---:|
| Five seeds | Repeated | 3.480 | 3.452 | 3.537 |
| Five seeds | Alternating | 3.493 | 3.455 | 3.530 |
| Repeat process | Repeated | 3.479 | 3.435 | 3.529 |
| Repeat process | Alternating | 3.469 | 3.433 | 3.568 |
| Held out | Repeated | 3.483 | 3.447 | 3.555 |
| Held out | Alternating | 3.484 | 3.446 | 3.555 |

The historical 3.465 ms parent is useful context. Estimate the gain from the controls in the same process. [validate.cpp](validate.cpp) tests both orders, eight warmups then 32 measured calls per implementation, order, mode and seed. Repeated runs use consecutive blocks. Alternating runs switch after each call. Reported times are medians of block medians, with nearest-rank p95 over individual calls in each row. The shortest of 1,664 c2 calls was 3.409 ms. The longest took 3.755 ms.

Initial seeds were 113, 271, 577, 997 and 1523. Repeat used 577, 271 and 113. The frozen c2 then ran on 19441, 20327, 21517, 22159 and 23251. Each seed passed a full guarded dense check with read-only setup arrays and input, a check of every route index, and byte comparisons with the parent on random, zero, singleton and tile-boundary patterns. Timed calls checked the last tag.

## Schedule and register model

Each packet emits 128 records, equivalent to 64 original inputs across the two cosets. The 16 state vectors live in zmm0–15. Three blocks of incoming data occupy zmm20–31. Each block uses four parallel chains, each starting with one 16-byte load and continuing with three 16-byte inserts. This leaves four general vector temporaries at peak.

A diagonal acts on 16 state vectors. Each needs four packed 32-bit coefficients, one for each 128-bit lane. The low and high 16-bit halves give the GFNI factors for the original and byte-swapped data. Both selectors need only the first 16 bytes. The old implementation issued two memory-source byte permutations for most keys, with two short broadcasts at each of the final three positions to avoid overreading. The new implementation loads each 16-byte key once into an XMM register. VPERMW selects words 0, 2, 4, 6 and 1, 3, 5, 7, each repeated eight times. The two state products and XOR are unchanged. Full-width reads no longer straddle key lines.

* For the first seven D1 pairs, start loading the previous pair's keys at positions 8 and 10 of the next local block, counting before the inserted load groups and hints. Preserve both in zmm18–19. Move the transpose temporaries into the two registers whose input words have just been consumed. Reuse these after the stores for the selectors and swapped data. This keeps the two products independent. The final D1 pair uses the four-register sequence.
* Split each group of four index decodes from its four loads or inserts. Schedule those eight groups three body instructions apart for the five incoming blocks still needed in this packet. During D2 apply the same split and gap to the last of the three blocks preloaded for the next packet. Keep the existing seam, last-packet clamp and hint addresses.
* [diag.py](diag.py) models backwards liveness from the packet boundary, including XMM aliases and the old destination of ternary XOR. Over the body from label 1 up to the final region bookkeeping, peak occupancy stays 32. Mean occupancy rises from 26.087 to 26.494. Positions with all 32 live increase from 40 to 74. Key reads fall from 64 to 32 and instructions increase from 1,054 to 1,079. The 96 inserts and 96 GFNI byte multiplies remain. Linked disassembly shows three integer saves and restores, three stack argument reads, no nested calls and no vector spills.

## Isolating the overlap

[place.sh](place.sh) builds eight binaries with matching sets of 16 scan entry offsets. Seed 113 runs in forward then reverse binary order, with 32 scan measurements per position across two counter groups. Linked entry offsets match. Internal instruction addresses can differ. The table gives the median of 16 position medians in cycles per original input. The exact generator flags are in [labels](labels).

| Variant | Scan cycles | What changes |
|---|---:|---|
| orig | 8.091 | Parent |
| wide | 8.018 | D1 early loads using 64-byte reads and byte permutes |
| byte | 7.932 | Same schedule using 16-byte reads |
| head | 7.943 | D1 early narrow loads and word permutes only |
| tail | 8.010 | D2 narrow key schedule only |
| post | 7.958 | Both diagonals, D1 loads after stores |
| early | 7.903 | Both diagonals, D1 loads during insert chains, c2 |
| base | 7.960 | First combined schedule, c1 |

The paired median saving for early against post was **0.053 cycles**, winning 15/16 positions. The two have the same instructions. The narrow byte variant saved **0.083 cycles** over wide at 16/16. The full c2 won 16/16 against orig by a paired median **0.187 cycles**. These controls overlap and their savings should not be added. Early versus post measures load placement. Key permutations also run during the D2 inserts. Moving still more permutations next to inserts did not improve throughput in s17.

## Counters and alternatives

[pmc.cpp](pmc.cpp) alternates versions over three seeds, 11 samples per seed and event group. Multiplexed results are rejected. Values below are event medians per original input. Stall events overlap and do not measure compiler spills.

| c2 scan event | Batched | Diagonal |
|---|---:|---:|
| Cycles | 8.036 | 7.881 |
| Instructions | 16.670 | 17.061 |
| Loads | 8.395 | 7.901 |
| Load queue stalls | 0.753 | 0.342 |
| FP scheduler stalls | 2.173 | 1.658 |
| FP register stalls | 1.714 | 2.631 |
| Back-end slots | 28.464 | 26.961 |
| Front-end slots | 2.232 | 2.434 |

The producer measured 6.718 versus 6.727. The scan saved 0.155 cycles, about 36 µs at 4.5 GHz. Most of the load reduction matches the predicted 32 fewer key reads per 64 original inputs. FP register pressure went up despite a spill-free allocation. Removing up to 16 state copies through register renaming and reversing the first transpose groups did not help in s12. Other trials included broadcasts, aligned selectors, delayed gathers to free eight temporaries, changing route decode lead and shifting insert groups into the permutes. The initial s1 failed a generator assertion. The s3 sweep exposed reversed insertion order when positions exceeded the body length. Its partial results are discarded. s4 caps positions before merging and supersedes s3.

c1 measured 3.433 ms repeated and 3.443 ms alternating, but its repeated parent was unusually slow at 3.515 ms. c3 edged out c2 by 0.023 scan cycles in s17. In its standalone run c3 measured 3.451 ms repeated and 3.422 ms alternating with 7.919 scan cycles. Its unchanged producer varied considerably in the separate counter run. Only c2 received the full repeat and held-out tests. There is no consistent evidence to prefer c3.

3.4 ms at 4.5 GHz allows 14.59 cycles per input. The c2 phase medians already sum to 14.61 and wall time shows another 0.15–0.22 cycles to save relative to the target, depending on the run. Phase counters and wall times come from different executions. Next, measure cycles and elapsed time on the same full calls to separate actual frequency and intermittent producer slowdowns from the scan cost. For further scan work, target the number of vector destinations in the refresh butterfly. More aggressive key overlap alone looks unlikely to close the gap.

## Replay

The off-host evidence is in `C:/Users/peter/.codex/artifacts/permute_conv/diag438-peach-4cPgREbk`. It includes the source snapshots, build hashes, host records, raw timing and counter logs, disassembly checks, static models and summaries. Run `python -B verify.py <evidence-directory>` from this directory to verify 258 entries and regenerate the built sweep, standalone and placement assembly in memory. Regenerate binaries and objects on Peach. Remote scratch was removed after verification.

Use a fresh build directory containing the evidence root's source files and labels, with no result directories. Run serially under the existing guard. The placement script checks c1's binaries, so run it before the c2 build.

~~~sh
bash setup_diag.sh
bash release.sh c1 d_h5_a3_b2_split1_s2_x3_end1_q22_splitq1_y1_z1_g3
bash place.sh
python3 -B positions.py
bash release.sh c2 d_h5_a8_b2_split1_s3_x3_end1_q22_splitq1_y1_z1_g3
bash repeat.sh c2
python3 -B summary.py
python3 -B stats.py c2/pmc cy loads backend_slots frontend_slots inst fpreg fpsched loadq
~~~

For the selected standalone kernel, generate candidate.S with `python3 -B diag.py release d_h5_a8_b2_split1_s3_x3_end1_q22_splitq1_y1_z1_g3 >candidate.S`. Link the objects in [release.sh](release.sh) and use [diag.h](diag.h). The other labels are experimental. For a historical sweep, use its own run.sh, test.cpp, diag.py and args, quoting the seeds as a single shell argument.
