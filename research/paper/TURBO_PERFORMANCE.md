# Turbo SPIN measurements for Version 2

The [table checker](check_turbo_measurements.py) reads the retained CSV and
JSON records. From the repository root run
`python -B research/paper/check_turbo_measurements.py`. It checks the
transposed and forward tables, including the external rows against the
[previous comparison](figures/transposed_comparison.tex), plus the OT
stage, throughput, per-party and transmission tables. It does not run a
benchmark, validate the original measurements or replay a distance proof.

## Measurements after the manuscript freeze

The manuscript tables still describe the frozen build below. Two later runs on Peach supply the following updates.

| Workload | Frozen build | Follow-up |
| --- | ---: | ---: |
| Regular Silent OT sender alone, 2¹⁸ OTs | 1.315 ms | 1.299 ms |
| Regular Silent OT sender alone, 2²⁰ OTs | 6.881 ms | 6.655 ms |
| Regular Silent OT receiver with both parties resident, 2²⁰ OTs | 9.239 ms | 7.210 ms |
| Commitment and opening, 512 MiB square | 383.38 ms | 267.66 ms |
| Commitment and opening, 512 MiB longer rows | 387.95 ms | 268.35 ms |

The [Silent OT measurements](data/libote_turbo_ot_pr_20261221.json) use [libOTe ee95bcf9](https://github.com/osu-crypto/libOTe/commit/ee95bcf978b448945b9d9634f9b3b5f42dd90ead), its unmodified cryptoTools submodule and [SPIN 95041074](https://github.com/ladnir/spin_codes/commit/950410742be39fb7b59d20bf009dc9f345b833f6). The benchmark uses the standard Silent OT interface. The binary triple and OLE sessions have different outputs and timing boundaries. Use the `ots` loop in [measure.sh](bench/measure.sh) with the new frontend. All four digests matched. Each of 30 configurations ran in three serial processes with five warmups and 101 measured batches. Every paired batch passed verification. The off-host archive includes sources, dependencies, generated code, build and machine settings, executables, raw samples and checksums. Rebuild machine-specific paths and regenerate test inputs from the harness seeds. The run did not remeasure transmission bytes.

The [PCS measurements](data/turbo_pcs_stream_20261221.json) recover the complete table fields from the [streaming inner kernel study](bench/consumers/STREAM.md). Each shape has two processes with seven verified proofs each. The one-lane adapter uses the Fresh output policy. This run predates the final SPIN commit. Both proof sizes and checksums match the earlier runs. Flock uses a separate two-lane integration, so these timings cannot update the Flock ratios.

Before replacing the manuscript tables, rerun the standalone encoder and the two proof applications at the final pin. Recheck OT transmission counts and keep the independent comparison rows fixed. The paper's single-snapshot claim requires matching builds for all SPIN rows.

## December 21 frozen build

The manuscript's SPIN timings use the same source snapshot on Peach, a Ryzen 9 7950X with CPU 15 pinned at a requested 4.5 GHz, userspace governor and boost disabled. The archive SHA-256 is `229b1c782a58df8597908cd37a2c22427b83f535311373aade0471daa0cc5aa4`. This is a snapshot identifier, independent of the package version. The new default for generated AVX2 + GFNI is present, but these timings use the generated AVX-512 backend. We waited for builds and tests to finish before starting the serial timings.

The [campaign driver](bench/measure.sh) records the exact commands and order of the three passes. It expects the campaign build tree, test logs and build status files. The five locks and affinity setting keep benchmarks serial. For independent runs on another host use its commands with the corresponding local paths and an idle core. The table checks use the compact data below.

| Measurement | Retained records |
| --- | --- |
| In-place transpose, seven certified lengths, four seeds in both orders | [56 process medians and checksums](data/turbo_transpose_20261221.csv) |
| Encoder comparison, three lengths, cached forward and both transpose interfaces | [27 process medians](data/turbo_comparison_20261221.csv) |
| Matched forward and transpose, setup time and memory | [12 sets of process medians](data/turbo_forward_20261221.json) |
| Regular and stationary Silent OT | [Sender, receiver and stage totals](data/libote_turbo_ot_20261221.json) |
| Standalone PCS and integrated Flock | [SPIN proof measurements](data/turbo_applications_20261221.json) |
| One-lane PCS store-policy comparison | [Six controls](data/turbo_pcs_controls_20261221.json) |

### Encoders

Build the snapshot with GCC 15.2, CMake Release and `-DSPIN_TUNE=znver4`. Leave generated stages at AUTO. Link each of [forward.cpp](bench/forward.cpp), [cmp_bench.cpp](bench/cmp_bench.cpp) and [turbo_transpose_bench.cpp](bench/turbo_transpose_bench.cpp) with `g++ -O3 -DNDEBUG -std=gnu++20 -mtune=znver4 -Ispin/include` and the resulting libspin.a. The library tests and the five forward reference checks passed on Peach. The NEON test was skipped on x86. The matched forward run used streaming requests, including the generated cached scatter at the two smaller lengths. The cached forward comparison uses the staged path. At 2^20 the medians were 2.022 and 6.208 ms respectively. The seven-size sweep had a maximum absolute deviation of 3.39% among the eight process medians for each point.

### Silent OT

Use libOTe `1acd63e3` and cryptoTools `f30c7e8d`, GCC 15.2 Release, VAES and AVX-512 enabled. Set `LIBOTE_SPIN_SOURCE` to the absolute path of the frozen spin directory and `SPIN_TUNE=znver4`. The build links its own SPIN target. The repository's libOTe pin is unchanged. The 90 serial runs cover 30 configurations with five warmups and 101 timed batches in each process. Each result is the median of three process medians. The maximum absolute deviation for total time was 5.46%. Initial correctness checks passed for every run, as did all batches in paired runs. All four fixed-seed digests matched December 1. Transmission counts are retained from that campaign. At 2^20, regular streaming sender compression took 3.204 ms in libOTe. Standalone timing with repeated buffers is a different workload.

### Proof applications

Build Hypercat `d45fee64` with Flock `375ec837`, Rust 1.96, Clang 21 and `HYPERCAT_SPIN_SOURCE` set to the same absolute spin directory. Use `HYPERCAT_SPIN_TUNE=znver4`, `CXXFLAGS=-march=znver4`, Rust target CPU znver4 for spin_pipeline, and native with 64-byte function alignment for hypercat-flock. Both integrations linked byte-identical SPIN archives. The original tests passed. The serial proof runs started after a quiet minute, with unrelated processes monitored during the suite. All 28 PCS proofs and 36 Flock proofs verified. The PCS table uses the original single-lane streaming request for comparability. Flock uses two lanes. The Ligerito, Bolt and RS measurements are unchanged. The larger Bolt–Flock projection now rounds to 966 ms when using the updated surrounding-prover time.

The [adapter patch](bench/pcs_fresh.patch) exposes the existing Fresh policy in a separate Hypercat benchmark build. The SPIN library is byte-identical to the one used above. We ran the same square and rectangular workflows twice per policy with seven timed trials per process. We reversed both case and policy order for the second pass. All 84 proofs verified and the checksums agreed across policies. Square proving took 383, 320 and 303 ms with streaming, cached and fresh-output requests. The corresponding longer-row totals were 387, 323 and 301 ms. The fresh-output control remains above November's 274 and 273 ms.

### Follow-up on the PCS and OT regressions

The [consumer experiments](bench/consumers/README.md) isolate output layout in Hypercat and expansion-buffer placement in libOTe. The [measurements](data/turbo_consumer_controls_20261221.json) use the frozen SPIN libraries. The paper tables above retain their original application builds.

## Historical campaigns

The following sections preserve the earlier build instructions and receipts for comparison. The December 18 patch is only for that historical build.



### December 18 forward comparison

The [paper patch](bench/forward.patch) applies to SPIN 0.4.4 at
`79d45b7f`. The new path handles 128-bit records with a 64-byte-aligned
output and the default streaming policy at K > 2^18 on AVX-512. It stores
a separate inverse route at setup, streams each outer packet directly to
the output and fences before reading. The inner step prefetches six steps
ahead and uses cached writes to the lines it reads. The input stays intact.
The new table adds 2 MiB at K = 2^20. At that time, the earlier comparison and all
integrated application timings kept their original builds.

To reproduce on an idle Linux host with AVX-512 VBMI and GFNI, GCC 15.2,
CMake, Git and flock, start in the repository root. The script expects
CPU 15 by default. It builds in a fresh directory and runs the suite and
benchmarks serially. On Peach the governor was userspace, boost off, with
a 4.5 GHz cap. Keep the run directory for the log, sources and binaries.

```bash
set -euo pipefail
work=$(mktemp -d)
git -c core.autocrlf=false archive 79d45b7f spin | tar -x -C "$work"
cp research/paper/bench/{forward.cpp,forward.patch,run_forward.sh} "$work/"
cd "$work"
bash run_forward.sh 2>&1 | tee holdout.log
```

The [driver](bench/forward.cpp) checks every output byte against the scalar
reference on three seeds and both policies at all four timed lengths and
at K = 262272. The [run script](bench/run_forward.sh) measures setup
separately. Each timing is the median of three process medians, with
three warmups and 101 calls on reused buffers per process. K = 2^20
forward process medians were 3.102763, 3.094468 and 3.078177 ms. The
separate-output transpose median was 3.008077 ms. The in-place transpose
was 2.841986 ms. The JSON pins the driver, patch, script, binary, library
and log digests. The bench code is an experimental overlay on the released
library. It does not change SPIN's code parameters or the libOTe pin.

### Earlier runs and Reed–Solomon

The November 12 figure is a rounded report. The original Turbo forward samples
are unavailable here. The compiler tuning, revision and protocols also differ
between November and December. The runs do not isolate the effect of stores.

The [RS comparison](data/forward_rs_k20.json) retains two process medians for
each of three input and API configurations with receipt hashes. The ordinary
API took 16.621651 ms on average over the two process medians. All comparisons
count 128-bit records. The RS code has distance 1,048,577. For the parallel
binary code, the certified lower bound is 209,716 outside the ideal setup
failure event. RS uses cached stores on CPU 2. Turbo uses CPU 15.

### November 30

The [sweep harness](https://github.com/ladnir/spin_codes/blob/7ddcd16e/research/paper/bench/turbo_transpose_bench.cpp)
calls `transpose_inplace_bytes` on SPIN 0.4.3 at `43fdb2a2` with GCC 15.2.0
and Zen 4 tuning. The executable SHA-256 is
`af49515eab6482f5929a94a67bca3e8c61a9967d57a37745dccc0e49e9e7692b`.
Run serially with arguments `K seed calls`. For exponents 14, 16, 18, 20,
22, 24 and 26 use 2001, 2001, 1001, 301, 101, 31 and 11 calls, respectively.
Use seeds 113, 211, 2027 and 7919, then repeat in reverse order.
Each process warms up five times. Each table entry is the median of the
eight process medians, all within 1% of that entry.

### December 1

The [comparison harness](https://github.com/ladnir/spin_codes/blob/7ddcd16e/research/paper/bench/cmp_bench.cpp)
uses SPIN 0.4.4 at `79d45b7f`, GCC 15.2.0 and Zen 4 tuning. Each process
runs `cmp_bench K mode 101` after pinning to CPU 15. For each K run
`tout` (separate transpose), `tin` (in place) and `fwd` (forward) serially
in that order three times. The harness warms up three times per process.
The largest deviation of a process median from a cell median is 1.35%.
The [campaign notes](https://github.com/ladnir/spin_codes/blob/7ddcd16e/research/paper/REGULAR_OT_PERFORMANCE.md)
record the separate `info` outputs at K = 2^16, 2^18 and 2^20. Setup times
were 0.87, 3.1 and 13.0 ms, with 1.04, 4.14 and 16.56 MiB for setup and
2.03, 8.13 and 34.0 MiB for workspace. These are separate construction
measurements. The comparison CSV contains online timings only.

The [external comparison](../workstreams/transposed_comparison/README.md)
provides the non-SPIN rows. The [historical ledger](PRECOMPUTED_PERFORMANCE.md)
records the BCH–IMT quarter-rate result. Neither provides a controlled
comparison of Feistel permutations with tabulated versions of the same maps.

## Silent OT on December 1

The [per-process results](data/libote_turbo_ot_20261201.json) identify
libOTe `1acd63e3`, SPIN `79d45b7f`, the compiler and the executable digest.
The raw per-batch log is not included. Its recorded digest is in the JSON.
Regular mode uses full seeded setup. Stationary mode uses a heuristic bank
refresh outside the formal distance guarantees. The reported throughput
is local sender computation with supplied correlations. Paired runs time
the two parties separately on the same core.

Ryzen 9 7950X, `taskset -c 15`, boost disabled, 4.5 GHz cap, userspace governor.
libOTe, cryptoTools and SPIN are built by libOTe's CMake with GCC 15.2.0, Release,
`ENABLE_VAES=ON`, `ENABLE_AVX512=ON`; frontend SHA-256 `04baf3ff…`. Command:
`frontend_libOTe -spinOtBench -trials 101 [-logN n] [-regular] [-nt] [-consume] [-paired]`.
Each process runs 5 warmups and 101 batches; there are three serial processes per
configuration, under the shared benchmark locks after builds were idle. Each
entry is the median of the three process medians. Every process median of total time lies within
3.5% of its entry (the widest is regular streaming at K = 2^18).

`-check` digests (fixed seed) are unchanged from the 2026-11-30 campaign: regular
2^18 `992c4ea0…`, 2^20 `fc5f639b…`; stationary 2^18 `ac434307…`, 2^20 `2e674c0b…`.

Run each configuration serially. For exponents 13 through 18 and 20,
use streaming output (`-nt`) with and without `-regular`. At 18 and 20
also run cached stores, immediate consumption (`-consume`) with each store
policy, and the paired streaming case (`-paired -nt`). The byte counts
come from an untimed, separately instrumented binary that printed the
sender's outbound buffer length. They exclude the base correlations.
