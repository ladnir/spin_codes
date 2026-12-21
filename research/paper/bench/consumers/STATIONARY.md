# Cache use in paired Silent OT on Peach

The [libOTe patch](libote_stationary.patch) saves 0.68 ms per stationary pair and 0.84 ms per regular pair at 2²⁰. The largest saving comes from the receiver’s final hash. The stationary transpose still has a measurable gap to the regular transpose, even when the sender runs alone.

## Production frontend

Both parties took turns on CPU 15. Each party time covers expansion, compression, any code refresh and hashing. Setup, base correlations, transport and the verification loop are outside those times. Combined time sums the two parties within each sample before taking medians. The [receipt](../../data/turbo_stationary_20261221.json) includes individual process medians, diagnostic controls and checksums.

| OTs and distribution | Sender, ms | Receiver, ms | Combined, ms |
| --- | ---: | ---: | ---: |
| 2¹⁸ regular | 1.700 → 1.700 | 1.573 → 1.574 | 3.277 → 3.276 |
| 2¹⁸ stationary | 2.038 → 2.031 | 1.819 → 1.821 | 3.847 → 3.854 |
| 2²⁰ regular | 6.574 → 6.341 | 6.258 → 5.647 | 12.837 → 11.993 |
| 2²⁰ stationary | 7.279 → 7.124 | 7.014 → 6.493 | 14.303 → 13.620 |
| 2²¹ regular | 13.054 → 12.866 | 12.506 → 11.515 | 25.564 → 24.378 |
| 2²¹ stationary | 15.047 → 14.745 | 14.577 → 13.419 | 29.667 → 28.175 |

The 2¹⁸ runs stay below the new thresholds and changed by less than 0.2% in combined time. At 2²⁰ stationary expansion fell from 1.521 to 1.441 ms for the sender and from 1.643 to 1.476 ms for the receiver. The receiver hash fell from 0.989 to 0.749 ms.

## How close is the transpose at 2²⁰?

The timing probe puts timestamps around the SPIN call, excluding preparation and refresh. For split placement the receiver and verifier ran on CPU 7, which has a different 32 MiB L3 from CPU 15. Execution remained sequential. The last column includes the full peer verification loop so it captures the cost of reading back the streamed outputs.

| Distribution and placement | Sender transpose, ms | Receiver transpose, ms | Pair including check, ms |
| --- | ---: | ---: | ---: |
| Regular sender alone | 2.033 → 2.026 | — | — |
| Regular, same core | 3.157 → 2.934 | 3.223 → 2.891 | 14.582 → 13.734 |
| Regular, split | 2.206 → 2.211 | 2.431 → 2.170 | 12.900 → 12.397 |
| Stationary sender alone | 2.598 → 2.687 | — | — |
| Stationary, same core | 3.583 → 3.516 | 3.610 → 3.512 | 16.021 → 15.295 |
| Stationary, split | 2.657 → 2.652 | 3.035 → 3.056 | 14.039 → 13.546 |

With split placement the stationary sender matched its solo time within the observed variation. The stationary receiver remained about 0.37 ms above that reference. Its three transpose medians ranged from 3.017 to 3.138 ms, overlapping the previous 3.013–3.071 ms. The split receiver batch still improved from 6.277 to 5.902 ms. The complete stationary sender-only median rose from 6.023 to 6.066 ms, with one new run at 6.218 ms. This is a tradeoff to check on other CPUs.

The next control should isolate the banked refresh. Replaying identical prepared plans and inputs in a standalone timing harness immediately after refresh and again after warming would distinguish the cost of accessing a freshly updated plan from interference by the other party. Keep the required refresh in every stationary OT batch.

## Why the receiver got faster

Each party reads almost 32 MiB of cached seeds at 2²⁰. The receiver also writes a 16 MiB hashed result. Three changes survived the controls.

* Both parties reserve the stationary seed vector at configuration with the same alignment and Linux huge-page advice as the expansion output. This moves the allocation earlier. The OS decides whether to use huge pages.
* The packed receiver saves each tree sum in the existing receive buffer before receiving the peer message. One fence after the streamed stores orders all 312 puncture reads. The receiver applies each correction before reusing the buffer for the message. There is no new allocation or SIMD array in the coroutine.
* For separate packed SPIN outputs of at least 2²⁰ OTs on x86-64 with AVX-512, VAES and BMI2, the receiver hashes 32 blocks at a time and streams whole cache lines. It carries choice bits across output alignment boundaries. Small and in-place results keep the existing hash loop.

The largest effect came from streaming the final hash. In the same-core stationary probe at 2²⁰ the original hash, a 512-bit cached hash and a 512-bit streaming hash gave receiver medians of 6.88, 7.04 and 6.43 ms with the other changes in place. Moving from one fence per tree to one per batch saved about 0.1 ms in its own control. The effects depend on cache state and cannot simply be added.

Changing prefetch distance alone did little for the transpose. Moving from 8 to 128 blocks ahead roughly doubled same-core expansion time. Keeping the final 40 of 312 trees cached increased the separate-L3 sender transpose from 2.62 to 2.82 ms in a single 41-batch comparison. The patch keeps the previous 8-block prefetch distance and streams every eligible tree.

The separate counter experiment recorded per-thread user-mode AMD fill events between expansion, preparation and transpose timestamps. The JSON gives median counts scaled by 64 bytes per fill and divided by 2²⁰. Event 0x44 used masks 0x08, 0x02 and 0x14 for near DRAM or I/O, local CCX cache and remote cache. Event 0x43 with mask 0x08 reports demand fills from near DRAM or I/O. These counts omit some traffic, including writebacks. The controls do not establish how many bytes reached DRAM or which array caused every miss.

## Reproduction

Start from the [packed receiver build](PACKING.md). Save its frontend and apply [libote_stationary.patch](libote_stationary.patch) at the libOTe root. Rebuild all dependent objects with the unchanged SPIN archive. Build the [paired timing probe](paired_probe.patch) separately for each revision. Link [streaming_receiver_test.cpp](streaming_receiver_test.cpp) as the only frontend source with the new library and the same flags to check hash and choice outputs against scalar AES.

Run [rerun_packing.sh](rerun_packing.sh) with `--stationary`, then the control frontend, new frontend, control probe and new probe paths in that order. The recorded run used an idle Peach, a Ryzen 9 7950X at 4.5 GHz with boost disabled. The paired campaign waited for a quiet minute and logged unrelated CPU use. All benchmark processes ran one at a time. The second of three passes reversed executable order. Each process used five warmups and 101 timed batches.

The off-host archive contains source snapshots, patches, build configuration, generated kernels, executables, raw timing and counter logs, and test results. Build directories and machine-specific paths must be regenerated on a new host.

All 16 selected libOTe tests and 165 receiver hash cases passed. Fixed-seed hashed outputs matched in 18 configurations, including requests on either side of 2²⁰. All 6,060 measured paired batches passed the peer check. The frozen SPIN archive matched byte for byte across all eight builds.
