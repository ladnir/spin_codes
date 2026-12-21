# Packing choice bits during Silent OT expansion

The [receiver patch](libote_pack.patch) cuts regular receiver time by 25.2% and stationary receiver time by 19.2% at 2²⁰ OTs on Peach. The control already streams large sender expansions. Both builds use the same SPIN static library. The [measurements](../../data/turbo_packing_20261221.json) include individual process medians and binary hashes.

## Paired batch times

Both parties ran sequentially on CPU 15. Each party timer includes expansion, compression and hashing. Stationary compression includes refreshing the code. The combined column adds the two times within each sample before taking medians. Setup, base correlations, transport and verification are outside those times.

| OTs and distribution | Sender, ms | Receiver, ms | Combined, ms | Combined reduction |
| --- | ---: | ---: | ---: | ---: |
| 2¹⁸ regular | 1.742 → 1.700 | 1.746 → 1.571 | 3.485 → 3.275 | 6.0% |
| 2¹⁸ stationary | 2.096 → 2.038 | 1.951 → 1.825 | 4.050 → 3.863 | 4.6% |
| 2²⁰ regular | 7.308 → 6.527 | 8.305 → 6.214 | 15.589 → 12.749 | 18.2% |
| 2²⁰ stationary | 7.536 → 7.252 | 8.652 → 6.989 | 16.172 → 14.244 | 11.9% |

The receiver previously read and rewrote a 32 MiB vector at 2²⁰ just to clear bit zero of every block. Now the VAES kernel clears that bit on store and accumulates the original hashes for tree corrections. Regular expansion also masks the two reconstructed siblings. After stationary corrections and base VOLE, the receiver clears the low bit again at each sparse point before inserting its choice. This preserves the padding and the stationary seed cache.

The fast path requires SPIN, packed choices, semi-honest mode, debug checks off, AVX-512 and VAES. Compact regular trees keep the separate pass. Public PPRF expansion and direct calls to receiver compression retain their original behavior. The receiver uses the sender's 32 MiB threshold for streaming aligned stores. It fences before reading a streamed stationary puncture. In the exploratory 51-batch runs at 2²⁰, switching from cached fused stores to streamed fused stores reduced receiver time from 6.643 to 6.247 ms for regular and from 7.582 to 6.925 ms for stationary. Those trials used a separate probe build.

## Remaining gap at 2²⁰

The [timing probe](paired_probe.patch) separates the transpose from packing and refresh. The interval from the end of expansion through packing fell from 1.082 to 0.002 ms for regular OT and from 1.993 to 0.742 ms for stationary OT on one core. Stationary refresh still runs every batch.

| Distribution and receiver CPU | Sender transpose, ms | Receiver transpose, ms |
| --- | ---: | ---: |
| Regular, 15 | 3.888 → 3.136 | 3.646 → 3.190 |
| Regular, 7 | 2.205 → 2.178 | 3.100 → 2.423 |
| Stationary, 15 | 3.719 → 3.570 | 3.390 → 3.596 |
| Stationary, 7 | 2.673 → 2.630 | 3.289 → 3.096 |

The sender stayed on CPU 15. The receiver and verifier moved together to CPU 7 for the separate-L3 runs. They still ran sequentially. The [earlier sender-alone reference](STREAM.md) was 2.028 ms for the regular transpose. Separate caches narrow the gap. The stationary receiver transpose actually slowed on CPU 15, although the complete batch got faster. The next useful control is to isolate how reading the stationary seed cache affects the ensuing transpose, with refresh and verification held fixed.

## Reproduction

1. Use libOTe `1acd63e3`, cryptoTools `f30c7e8d` and the [recorded build configuration](../../TURBO_PERFORMANCE.md). Apply [alignment](cryptotools_alignment.patch) inside cryptoTools, then [expansion](libote_expansion.patch) and [streaming](libote_stream.patch) at the libOTe root. Save this frontend as the control.
2. Apply [packing](libote_pack.patch) with `git apply` at the libOTe root and rebuild the frontend and dependent libraries. To reproduce the phase controls, apply the probe separately to both builds and link only the SpinOtBench frontend object with its libraries.
3. Run [rerun_packing.sh](rerun_packing.sh) with the old and new frontend paths, optionally followed by the corresponding two probes. Use an empty directory on an idle Peach. The campaign waited for a quiet minute and monitored unrelated CPU use during timing. Boost was off and the clock was 4.5 GHz. Each timing is the median of three process medians, with five warmups and 101 measured batches per process. The second pass reversed build order.

All 16 selected tests passed. Fixed-seed digests of hashed sender and receiver outputs matched for both distributions at 8,192, 65,536, 262,144, 1,048,576 and 1,048,704 requests. Every one of the 4,848 measured batches in the final comparison passed the full peer check. The off-host archive includes source snapshots, patches, dependencies, generated kernels, binaries, build records and raw samples. Regenerate the build directories and machine-specific paths on a new host.
