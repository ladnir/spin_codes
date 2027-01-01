# Independent coset schedules for the 8 KiB handoff

Use **confirmation ID 3** for K = 2^20 on Peach. It took 2.676 ms standalone and 85.42 ms for 32 fresh planes. This is a small, repeated gain over [the first in-place pipeline](../handoff/README.md). The rate, map, input and output layout, 8 KiB prefix tile, 32 MiB plus 608 KiB of scratch, input hint targets and [eight-index scan](../decode/README.md) are unchanged. Production dispatch is untouched.

## End-to-end results

| ID | Producer | Standalone ms | Reversed order ms | 32 fresh planes ms |
|---|---|---:|---:|---:|
| 0 | Original serial prefix and mixer | 2.80398 | 2.80068 | 89.763 |
| 1 | Previous pipeline, handoff ID 3 | 2.68528 | 2.68257 | 85.580 |
| 2 | Overlap 16 and 8 prefix loads respectively | 2.68816 | 2.68451 | — |
| 3 | Advance hints, keys and four products on first side | 2.67608 | 2.67577 | 85.420 |
| 4 | Advance hints and first two key loads | 2.67703 | 2.67678 | 85.433 |
| 5 | ID 3 plus four carried inputs | 2.67828 | 2.67495 | 85.412 |
| 6 | ID 3 with eight prefix product registers | 2.67838 | 2.67577 | — |
| 7 | Advance hints alone with renamed products | 2.68106 | 2.67755 | — |

ID 3 beat ID 1 in 15/15 initial and 12/12 reversed standalone pass medians and all 12 fresh pass medians. The median paired savings across plan seeds were 9.21 µs, 7.29 µs and 0.229 ms respectively. Differences of overall medians can differ from paired savings. These are repeated runs on one CPU, with shared conditions within each pass. The data distinguish ID 3 from ID 1 more clearly than they distinguish IDs 3–6. ID 3 avoids the extra address checks, reads and longer live ranges of ID 5.

## Schedule and register model

Two mixer pairs consume the 16 tile slots filled by one iteration of the other prefix. The mixer for offset 0 overlaps the offset-32 prefix. This side has 326 instructions per iteration including input hints. The mixer for offset 32 overlaps the next block's offset-0 prefix and has 278 instructions. [emit.py](emit.py) takes the pinned assembly and varies the sides independently.

The previous schedule begins the second pair's odd input loads before the first pair's eight streaming stores. ID 3 also moves the second hint group, four packed key loads, four GF multiplications and the first pair of key shuffles before those stores, only on the 326-instruction side. The first pair's eight results still occupy z0–3 and z9–12. Four products go to z13–16 and the subsequent folded XORs put them back into z0–3. The second side retains its prior schedule. Both sides launch 16 prefix loads before the second store burst.

The linked steady producer in IDs 1 and 3 has 4,861 instructions per 512 inputs, including 392 affine and 704 multiply operations. Explicit operand totals are 38,208 bytes read and 32,768 written. Both have the same [optimistic issue estimate](../README.md) of 1,672 cycles per block versus roughly 2,624 measured for ID 3. The gap includes memory and scheduling costs. It cannot be treated as a prediction of achievable improvement.

| First side, linked assembly | ID 1 | ID 3 | ID 5 |
|---|---:|---:|---:|
| Peak live ZMMs | 32 | 32 | 32 |
| Mean live ZMMs | 20.07 | 20.78 | 21.58 |
| Vectors live across the branch | 4 | 4 | 8 |
| Peak vector destinations per 96 instructions | 92 | 87 | 88 |

[pressure.py](pressure.py) measures architectural liveness and cyclic destination density. There were no stack accesses in the hot loops. The explicit tile is allocated by the caller. A lower burst of destination writes is consistent with reduced physical register pressure, even though architectural liveness increased. The counters do not directly measure rename occupancy.

| Producer event per input | Original | Shared pipeline | ID 3 |
|---|---:|---:|---:|
| Outer cycles, group 3 | 5.669 | 5.152 | 5.124 |
| Store queue dispatch stalls | 0.857 | 0.0165 | 0.0150 |
| FP register dispatch stalls | 1.258 | 1.565 | 1.482 |
| FP scheduler dispatch stalls | 1.438 | 1.534 | 1.588 |
| Backend slots | 22.77 | 19.88 | 19.65 |
| Frontend slots | 0.268 | 0.459 | 0.484 |

Group 4 measured 5.140 → 5.108 outer cycles and group 5 measured 5.156 → 5.127. The counters were collected in separate runs and stall causes may overlap. The unchanged inner measured 6.301 → 6.303 in group 3. Its load-queue signal remained about 2.11 per input.

## Scope of the search

* **grid** varies the streaming store position across a 7 × 5 matrix. The best apparent eight-load variant lost in confirmation.
* **drain** writes ready prefix groups of 1, 2, 4 or 8 vectors earlier or changes the store order. It did not yield a convincing gain.
* **order** builds read and overwrite dependencies, rotates 2–12 temporary names and schedules by remaining path length. Four cycles for GFNI and one for logic are scheduling assumptions, with two abstract issue slots per cycle and one GFNI per cycle. No delays are inserted in machine code.
* **carry** preloads four operands into z9–12 for the next mixer iteration. A conditional move redirects the unused final read to a valid tile address. **pair** varies overlap between the mixer pairs. **combine** crosses promising schedules with the prefix and hint options.

The two comma-separated configurations in each layout file describe mixer sides 0 and 32. The fields in order are prefix instructions before the final streaming burst, local store group, temporary width, priority bias, carry position and pair schedule. Missing fields default to zero. The plain 16, 16 control reproduces the prior assembly after symbol substitution.

## Verification and replay

Benchmarks ran serially on Peach CPU 2, Ryzen 9 7950X, 4.5 GHz limit, boost disabled, GCC 15.2. Seed 113 screened schedules. The other three seeds 271, 577 and 1297 were reserved for confirmation in this experiment. Plan seeds share a deterministic payload. Timing includes both stages and fences, excluding setup, input generation, validation and PCS hashing. Each fresh sweep reads 512 MiB of disjoint input and retains 1 GiB of output. Standalone had eight warmups and 5 × 31 calls, then 4 × 37 in reordered runs. Fresh had three warmups and 4 × 5 sweeps. Counter groups used 3 × 17 calls. Take medians within each pass, across passes and across seeds.

[report.py](report.py) verified 235 guarded dense comparisons and 52,770 timing rows. All seven output digest groups matched the joint archive. [slots.py](slots.py) checks the tile read and write mapping through priming and two full blocks. The final generator reproduced all seven builds' assembly and bindings. [repeat.sh](repeat.sh) expects the joint, outer, decode and handoff records in that order and REPO set to the pinned Git clone. The driver was syntax checked and the component suites ran separately. The private record and restore notes are in C:/Users/peter/.codex/artifacts/permute_conv/cosettiming37-peach-8HDKmnG8. All 202 manifest entries, 99 Git files and 27 inherited files matched before clearing Peach scratch.

## Next experiment

At the observed 11.431 cycles/input in 2.676 ms, reaching 2.5 ms still needs about 0.75 cycles/input. Holding the producer at 5.12 would require roughly 5.56 from the scan. That is near the [small working-set diagnostic](../residency/README.md). I would keep ID 3 and test a different way to feed the inner. Vary the spacing between individual 16-byte lane loads inside each of its four parallel insert chains, with route decoding and hint targets fixed. Measure peak loads per rolling window, register lifetime, load-queue stalls and total time. Retain only schedules that win across the uninterrupted workloads.
