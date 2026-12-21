# Streaming PCS output and paired OT on Peach

The [measurements](../../data/turbo_stream_20261221.json) are a follow-up to the [split adapter](PHASES.md). The PCS runs include the new streaming-output inner kernel. All OT runs retain the previous SPIN archive. The paper tables retain their earlier comparison builds.

## PCS

For these single-lane matrices, select `OutputStores::Fresh` and use a 64-byte aligned destination. The generated AVX-512 scatter writes to existing scratch. The new inner kernel reads from scratch and writes directly to the retained matrix. Hypercat needs only the [Fresh adapter](../pcs_fresh.patch) on its original revision. The private split adapter and its second plan are unnecessary.

| Median time, ms | Square, 512 × 2¹⁶ | Longer rows, 128 × 2¹⁸ |
| --- | ---: | ---: |
| Standalone, same input and output | 53.76 | 53.83 |
| Standalone, new input and same output | 54.64 | 54.49 |
| Standalone, new input and new output, Fresh | 64.46 | 65.35 |
| PCS encoding with previous Fresh | 98.01 | 97.66 |
| PCS encoding with private split adapter | 66.09 | 66.78 |
| PCS encoding with new Fresh | **64.17** | **64.76** |
| New commitment and opening | **267.66** | **268.35** |

The new application and standalone runs agree within 1% when both retain the 1 GiB output. The application achieves 83.8% and 83.1% of repeated-buffer throughput. Reported workspace fell from 5,476,352 to 2,129,920 bytes for square, and from 21,905,408 to 8,519,680 bytes for longer rows. The additional 10–11 ms relative to warm encoding remains. The streaming schedule experiments measured roughly 28 ms in scatter and 38 ms in the fully non-temporal inner stage. Short chunks alternating two planes increased runtime. The selected schedule uses cached stores for two lines in every 16 and non-temporal stores for the other 14.

The [matrix control](matrix.cpp) uses six timed passes after checking output bytes. The PCS runs used CPU 15, one thread and the same 512 MiB inputs and hash layout as before. The new and split builds each ran two processes per shape, seven samples per process, in reversed order. The previous Fresh build ran once per shape. All 70 proofs verified with the previous checksums and proof sizes. The regression tests compare every output byte against the scalar implementation at both matrix dimensions.

## Paired OT at 2²⁰

Peach has a 32 MiB L3 for cores 0–7 and another for cores 8–15. The parties took turns in one thread. CPU 15 ran the sender. Affinity changes and the full hashed-OT check occurred outside the party timers. The [diagnostic patch](paired_probe.patch) adds separate transpose timestamps. These times exclude refresh, choice packing, expansion and hashing. The complete batch times include all of those operations that apply to each party.

| Regular OT configuration | Sender transpose | Receiver transpose | Sender batch | Receiver batch |
| --- | ---: | ---: | ---: | ---: |
| Sender alone | 2.028 | — | 5.413 | — |
| Receiver allocated and idle | 2.025 | — | 5.423 | — |
| Both parties and check on 15 | 3.872 | 3.601 | 7.284 | 8.153 |
| Shared immutable regular map on 15 | 3.837 | 3.582 | 7.268 | 8.226 |
| Check alone on 7 | 3.887 | 3.466 | 7.380 | 8.586 |
| Receiver on 7, check on 15 | 2.996 | 2.911 | 6.413 | 7.391 |
| Receiver and check on 7 | **2.197** | **3.145** | **5.758** | **7.545** |

Each cell is the median of three process medians in milliseconds, with 51 timed batches per process after five warmups. Every paired batch passed the hashed-output check. A second build tested different receiver masking schedules. With its original mask loop, sender transpose was 3.84 ms with both parties on core 15, 3.78 ms with the receiver and check on core 14, and 2.20 ms with those operations on core 7. Changing the receiver's masking stores or scan direction gave no consistent end-to-end win.

Stationary sender compression including refresh measured 3.13 ms alone, 4.53 ms on one core with both parties, and 3.11 ms with the receiver and check on core 7. The receiver's corresponding paired totals were 8.64 and 8.53 ms. Moving the receiver and check to another L3 mainly helped the sender.

The evidence points to cache interference from active work between transposes. Allocating the receiver alone had little effect. In a separate control, 96 MiB of reads between prepared transposes increased time from 1.99 to 2.74 ms. Writes raised it to 2.79 ms, and a second transpose plus those writes to 3.20 ms. These synthetic controls explain part of the slowdown. They do not establish a unique cause.

## Reproduction

Use the [previous build flags](../../TURBO_PERFORMANCE.md) and [serial locks and command lines](rerun_consumers.sh). For PCS use one lane and `--output-stores fresh` on Hypercat `d45fee64` with the Fresh adapter. Compile the matrix control against the PCS static archive. For OT apply the diagnostic patch after the [streaming leaf patch](libote_stream.patch) and its prerequisites. It supplies its own Linux main, so link only the SpinOtBench frontend object against the rebuilt libraries. Use `-nt -logN 20 -trials 51` and add `-regular` for regular OT. Add `-paired` for both parties, `-rx 7` for remote L3 placement and `-checkcpu 15` to return verification to the sender. The verifier follows the receiver by default. The placement experiment measures sequential execution and does not predict concurrent two-host throughput.
