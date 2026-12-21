# Peach consumer checks, December 21

The [composed random OT path](composed/README.md) uses SPIN's reverse stream and an opt-in libOTe adapter. It measures both endpoints together and compares generated C++ and assembly against the buffered and tiled prototypes.

The [throughput follow-up](PHASES.md) measures the remaining gap to standalone encoding and tests direct PCS matrix output and streaming OT expansion on top of these patches.

The [streaming inner kernel and paired OT study](STREAM.md) supersedes the experimental PCS split adapter for the measured dimensions.

The [receiver packing follow-up](PACKING.md) removes the separate pass over the expanded OT vector and measures both parties again.

The [stationary expansion and receiver hash follow-up](STATIONARY.md) measures the paired gains, including verification, against the packed receiver.

The [banked refresh experiment](bank/README.md) isolates the route change and tests two scratch-store policies at 2²⁰ without changing the installed SPIN library.

The [integrated banked kernel](NATIVE.md) follows that experiment with a size sweep and a separate test of fusing stationary PPRF expansion with transpose.

These [measurements](../../data/turbo_consumer_controls_20261221.json) use the [frozen SPIN snapshot and build flags](../../TURBO_PERFORMANCE.md). The SPIN static archive in each application matched its earlier build byte for byte. The patches here target the benchmark revisions. They leave the SPIN source and the paper's comparison tables unchanged.

## Retained PCS matrix

The one-lane prover writes a different 2 or 8 MiB plane on every call, filling a retained 1 GiB matrix. The standalone benchmark reuses a destination. With the original streaming request the encoder scatters into each new destination and then processes it in place. A fresh-output hint changes the scatter policy. Staging instead reuses a single plane and streams a contiguous copy into the matrix. The copy and fence are timed. The extra workspace is allocated once and retained between commitments.

| Matrix | Streaming | Fresh | Staged | Encoding, streaming → staged | Extra staging space |
| --- | ---: | ---: | ---: | ---: | ---: |
| Square | 382.92 ms | 302.06 ms | 296.31 ms | 178.77 → 92.58 ms | 2 MiB |
| Longer rows | 387.11 ms | 300.54 ms | 297.02 ms | 183.96 → 93.78 ms | 8 MiB |

Each cell is the median of 14 observations from two processes with reversed shape and policy order. Totals cover commitment and opening. Leaf hashing and opening each moved by less than half a millisecond between streaming and staged. All 84 proofs verified, with the same recorded checksums and proof lengths as the original runs for each shape. The benchmark reported zero timed Rust allocations. All 33 selected SPIN and Brakedown tests passed.

Use Fresh for the simplest change. Staging buys another 5.75 and 3.52 ms on these two workloads. It still leaves 22.76 and 23.76 ms above November's 273.55 and 273.26 ms. Those older timings used a different SPIN revision. A useful next measurement would time the copy separately and compare the old and new forward paths on cold destinations.

## Silent OT

On Peach the original sender and receiver expansion buffers both started 32 bytes into a cache line. At 2^20 this prevents the aligned streaming path for the in-place transpose. The diagnostic build varied alignment and Linux huge-page advice independently. Each pilot cell below averages two process medians with 71 batches per process. The advice covered only full pages owned by each buffer. Page promotion was not measured.

| Sender at 2^20 | Original | 64-byte alignment | Page hint | Both |
| --- | ---: | ---: | ---: | ---: |
| Regular | 6.890 ms | 6.408 ms | 6.685 ms | 6.256 ms |
| Stationary | 7.458 ms | 7.324 ms | 7.201 ms | 7.350 ms |

For expansion buffers of at least 8 MiB the patch requests 64-byte alignment for regular OT and keeps the allocator's usual alignment for stationary OT. It requests huge pages for both on Linux. All changes occur during configuration. The stationary leaf pass slowed down in the alignment pilot, offsetting the benefit of faster compression.

| Size and mode | Sender alone, stock → patched | Paired sender, stock → patched | Paired receiver, stock → patched |
| --- | ---: | ---: | ---: |
| 2^18 regular | 1.296 → 1.298 | 1.968 → 1.728 | 1.755 → 1.735 |
| 2^18 stationary | 1.353 → 1.283 | 2.094 → 2.110 | 1.908 → 1.917 |
| 2^20 regular | 6.893 → 6.237 | 8.661 → 7.691 | 9.193 → 8.212 |
| 2^20 stationary | 7.458 → 7.204 | 9.018 → 8.738 | 9.834 → 9.366 |

All values are milliseconds per batch, the median of three process medians of 101 batches. The second pass reversed executable order. Paired columns measure the two parties separately with both resident. At 2^20 regular sender compression fell from 3.213 to 2.521 ms and stationary compression including refresh fell from 4.253 to 3.996 ms. Eight Silent OT tests passed. All four fixed-seed digests matched. Each process checked its initial hashed OTs and each paired process checked every timed batch.

## Reproduction

1. Start with clean source trees at Hypercat `d45fee64`, libOTe `1acd63e3` and cryptoTools `f30c7e8d`. Build a stock libOTe frontend first and save the executable. Use the same SPIN source for all builds.
2. Apply [cryptotools_alignment.patch](cryptotools_alignment.patch) inside cryptoTools and [libote_expansion.patch](libote_expansion.patch) at the libOTe root with `git apply`. Rebuild the frontend and all dependent objects. The cryptoTools helper preserves the vector type required by the PPRF interface.
3. Apply [pcs_matrix.patch](pcs_matrix.patch) at the Hypercat root. This includes the Fresh adapter, so start from the original revision. Build `spin_pipeline` with `--release --features spin-bench` from `exploration/haraka-commit-bench`. Use `--output-stores fresh` or `--output-stores staged`. Staging requires one lane. In the library, select the policy with `set_commit_output_stores` before the first commitment. The default stays streaming.
4. On an idle Peach with boost off and CPU 15 at 4.5 GHz, run the [serial replay script](rerun_consumers.sh) from an empty results directory. Supply three absolute executable paths in order, stock frontend, patched frontend and patched pipeline. The script takes the five benchmark locks. The recorded campaign also waited for a quiet minute and monitored unrelated CPU use. No competing work crossed its threshold.
