# Why 128 more binary triples cost 2.68 ms

On Peach, requesting 524,416 triples took **10.17 ms** per repeated batch, up from **7.49 ms** for 524,288 triples. The [tested patch](libote_compact.patch) brings the larger request down to **9.48 ms**. It preserves the two correction sums, the wire layout and the binary session API. It remains an optional patch on top of the [regular streaming implementation](../README.md).

## What changes at the boundary

Each triple consumes two OTs. SPIN consumes two blocks per OT. The regular PPRF divides the blocks among 128 trees in this range. Adding 128 triples therefore adds four live leaves per tree.

| Triples | Requested leaves per tree | Padded leaves per tree | Hashes at the leaf level per party | Repeat bytes, both directions |
| ---: | ---: | ---: | ---: | ---: |
| 524,160 | 16,380 | 16,384 | 2,097,152 | 77,301 |
| 524,288 | 16,384 | 16,384 | 2,097,152 | 77,301 |
| 524,416 | 16,388 | 32,768 | 4,194,304 | 82,421 |

These counts are derived from the logged tree geometry and the expansion loops. They count the child hashes in the bulk leaf kernel. Each party computes all eight lanes and accumulates all raw values into the two correction sums. Only the live lanes reach the output. At the larger size, 2,096,640 leaf hashes per party contribute to the sums without producing output blocks. Dropping those terms would change the existing protocol computation.

The power-of-two case also clears the receiver's choice bit during leaf stores. The prior compact path scans the tile a second time to clear it. The point just below the boundary isolates this effect because it has the same depth as the power-of-two case.

## Receiver measurements

Times are ms per repeat at 1 ms added RTT. The [instrumented build](Probe.h) records elapsed time on each pinned worker. The receiver finished last in the typical run. Both parties perform the tree work concurrently, so adding their times would double-count overlapping work.

| Receiver stage | 524,160 | 524,288 | 524,416 | 524,416 patched |
| --- | ---: | ---: | ---: | ---: |
| Internal tree expansion | 0.689 | 0.683 | 1.354 | 1.359 |
| Leaf hashing, sums and stores | 1.232 | 1.270 | 2.435 | 2.390 |
| Clear choice bits and set punctures | 0.751 | 0.003 | 0.754 | 0.003 |
| Await correction frames | 1.489 | 1.499 | 1.611 | 1.605 |
| SPIN transpose | 2.036 | 2.081 | 2.029 | 2.062 |
| Final hash and share packing | 0.738 | 0.735 | 0.735 | 0.736 |

Across the boundary, receiver tree and leaf work grows by about 1.84 ms and choice handling by 0.75 ms. Sender tree and leaf work grows from 1.93 to 3.78 ms. The SPIN transpose stays around 2 ms. The correction wait includes time waiting for the sender. The table omits setup, fresh base correlations and other small costs. Stage medians were taken independently and need not sum to paired elapsed time.

## Isolating the changes

The first change clears the low bit of each receiver block at the compact store, after computing the raw correction sums. The second handles the suffix with four live lanes per row. It stores one full vector per side and skips a masked store with an empty mask. Both vectors still enter each sum. At width 16,388, just two of the 2,048 parent rows have five live lanes. The other 2,046 have four.

Uninstrumented paired wall time in ms at 1 ms added RTT follows. All three builds used the same generated C++ SPIN library.

| Binary triples | Previous | Clear on store | Also specialize four lanes |
| ---: | ---: | ---: | ---: |
| 262,272 | 6.275 | 5.939 | 5.891 |
| 393,216 | 7.226 | 6.675 | 6.677 |
| 524,160 | 8.197 | 7.526 | 7.507 |
| 524,288 | 7.494 | 7.512 | 7.555 |
| 524,416 | 10.171 | 9.605 | 9.477 |
| 524,544 | 10.144 | 9.579 | 9.392 |
| 655,360 | 11.148 | 10.459 | 10.504 |
| 917,504 | 13.289 | 12.197 | 12.125 |
| 1,048,576 | 13.472 | 13.546 | 13.514 |

At 524,416 triples the combined patch saved 0.67–0.80 ms across six passes. The four-lane specialization beat clearing on store alone on all six passes at this point. At zero added RTT its incremental effect was mixed. At the two full-tree sizes the combined medians were 0.04–0.06 ms slower. The main remaining cost is the depth increase. For sustained workloads, the next test should supply requests from a queue of fresh, fixed-size triple batches and account for extra storage and unused shares.

## Checks and reproduction

[LeafCheck.h](LeafCheck.h) checks 2,035 even compact widths, both raw and low-bit-cleared stores, both correction sums, and guard values on each side of the destination. [Reference.h](../Reference.h) checks both parties' packed shares against the ordinary expansion, explicit input permutation and original compressors. The combined patch passed at 13 sizes with and without stage timing. All timed batches checked the reconstructed correlation and base counts.

Peach used a Ryzen 9 7950X, boost disabled at 4.5 GHz, GCC 15.2 and the original [loopback relay](../README.md#reproduction). Both peers run in one process on CPUs 15 and 7, with the relay on CPU 4. Wall time includes fresh base correlations, expansion, transport, SPIN, packing and flush. Verification is outside the timer.

Use a fresh directory beside the pinned `regularstream/` and `finalcomposed/` builds with the campaign's `locks` file in their parent. Copy this directory's files there and run the following serially.

```sh
python3 build.py
bash measure.sh
python3 report.py . results.json
```

[build.py](build.py) prepares isolated overlays and uses the earlier build commands. [measure.sh](measure.sh) runs one paired benchmark at a time. The uninstrumented sweep uses all six orders of the three variants, 11 cases and 19 batches per process. The stage sweep uses three passes, two variants and five cases. Each process discards the initial batch for repeat timing. Tables report medians of process medians. The [data](../../../../../../data/turbo_ot_compact_20261221.json) include the OLE case, zero added RTT, sender and receiver measurements, and checksums.

The verified off-host archive holds sources, scripts, original and experimental binaries, raw logs, compile and link commands, machine settings, and prerequisite checksums. Regenerate synthetic test inputs from the harness seeds and rebuild machine-specific paths when changing hosts.
