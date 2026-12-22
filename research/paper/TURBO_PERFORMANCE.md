# Turbo SPIN measurements for Version 2

The [table checker](check_turbo_measurements.py) reads the retained CSV and
JSON records. From the repository root run
`python -B research/paper/check_turbo_measurements.py`. It checks the
transposed and forward tables, including the external rows against the
[previous comparison](figures/transposed_comparison.tex), plus the OT
stage, throughput, per-party and transmission tables. It does not run a
benchmark, validate the original measurements or replay a distance proof.

## SPIN 0.4.5 on Peach, December 21–22

All Turbo SPIN results in the manuscript use [95041074](https://github.com/ladnir/spin_codes/commit/950410742be39fb7b59d20bf009dc9f345b833f6).
The source archive SHA-256 is `75d7bcea712871fbb04eb5d84e25a8ce28c7531b44fdca002c809efd59d4ff85`.
We pinned one thread to CPU 15 of a Ryzen 9 7950X with the userspace
governor, a requested 4.5 GHz and boost disabled. All runs were serial.
The external comparison measurements, including full-length RS, are unchanged.
Run `python -B research/paper/build_application_tables.py --check` to
check the generated application tables as well.

| Measurement | Retained records |
| --- | --- |
| In-place transpose, seven certified lengths, four seeds in both orders | [56 process medians and checksums](data/turbo_transpose_v045.csv) |
| Encoder comparison, three lengths, cached forward and both transpose interfaces | [27 process medians](data/turbo_comparison_v045.csv) |
| Matched forward and transpose, setup time and memory | [12 sets of process medians](data/turbo_forward_v045.json) |
| Regular and stationary Silent OT | [Sender, receiver and stage totals](data/libote_turbo_ot_v045.json) |
| Standalone PCS and integrated Flock | [SPIN proof measurements](data/turbo_applications_v045.json) |
| One-lane PCS store-policy comparison | [Six controls](data/turbo_pcs_controls_v045.json) |

### Encoders

Build SPIN with GCC 15.2, CMake Release, `-DSPIN_TUNE=znver4` and automatic
kernel selection. Peach uses generated AVX-512 assembly. Link
[forward.cpp](bench/forward.cpp), [cmp_bench.cpp](bench/cmp_bench.cpp)
and [turbo_transpose_bench.cpp](bench/turbo_transpose_bench.cpp) separately
with `g++ -O3 -DNDEBUG -std=gnu++20 -mtune=znver4 -Ispin/include` and
`build/libspin.a`. The library tests passed on x86, with NEON skipped.
The scalar reference check covered three seeds and two policies at five sizes.

At K = 2²⁰ the matched run took 2.041 ms forward, 2.059 ms for the
separate-output transpose and 2.093 ms in place. The forward request
uses the streaming interface. The cached request in the comparison
harness takes a different path and took 6.224 ms. The independent
four-seed in-place sweep gave 2.095 ms. The largest deviation of a
process median from its size's median in that sweep was 5.69%.

### Silent OT

Use [libOTe ee95bcf9](https://github.com/osu-crypto/libOTe/commit/ee95bcf978b448945b9d9634f9b3b5f42dd90ead),
cryptoTools `f30c7e8d`, GCC 15.2 Release, VAES and AVX-512 enabled,
`SPIN_TUNE=znver4` and `LIBOTE_SPIN_SOURCE` pointing at the snapshot.
The standard Silent OT interface uses the `ots` loop in [measure.sh](bench/measure.sh).
Each of 30 configurations ran in three processes with five warmups and
101 measured batches. The [original timing record](data/libote_turbo_ot_pr_20261221.json)
supplies the process medians. The four fixed-seed digests matched the
earlier build and every paired batch verified. At K = 2¹⁸ the regular
sender alone took 1.299 ms and the stationary sender took 1.288 ms.
These timings exclude base correlations and transport.

[wire.py](bench/wire.py) relinks the same CMake frontend from
`../libreview/source` with a counter after the buffering socket's
`getOutbound()`. In each of 14 configurations the first batch used 24
more bytes than each of the next five. The table reports those repeated
counts. This separate check did not instrument the timed executable.

### Proof applications

Build Hypercat `d45fee64` with [the output-policy patch](bench/pcs_fresh.patch),
Flock `375ec837`, Rust 1.96, Clang 21, `HYPERCAT_SPIN_SOURCE` pointing at
the same snapshot, `HYPERCAT_SPIN_TUNE=znver4` and `CXXFLAGS=-march=znver4`.
Use a znver4 Rust target for spin_pipeline and native with 64-byte function
alignment for hypercat-flock. Both builds linked byte-identical SPIN archives.

The main run began after one quiet minute. All 28 one-lane PCS proofs
with fresh output and all 36 two-lane Flock proofs verified. The table
uses pooled medians of 14 and 18 trials per case, respectively.
An independent policy comparison with the same PCS binary verified 84
proofs and matched checksums within each shape. It reversed policy and
shape order on the second pass. The fresh-output trials in that comparison
are separate from the main run. The Bolt–Flock projections use the new
surrounding-prover times and the original Bolt cost model.

### Reproduction and archive

[measure045.sh](bench/measure045.sh) records the wire, encoder and proof
commands. [controls045.sh](bench/controls045.sh) uses [locks](bench/locks)
for the later policy comparison. These are campaign drivers. In the run
directory they expect the binaries in `bin/`, the SPIN build and source
archive, the scalar check log and the build exit codes in `build045.exit`
and `wirebuild.exit`. Save the first driver's exit code in `measure045.exit`
before the second. Run one driver at a time on an idle host.

The verified off-host archives are `output/peach-pr-review-20261221/ot-review.tar.zst`
(SHA-256 in the OT record) and `output/peach-final-v045/final045.tar.zst`
(SHA-256 `2c49dd7142cc3c66f2104c013bd27e6a22d6d7c37b650344c7a9f7418afae53b`).
They retain the sources, configuration, dependencies, generated code,
executables, raw samples and manifests outside Git. Rebuild for local
paths and regenerate test inputs from the harness seeds. The policy
monitor recorded the archive checksum process after the driver exited.
The main proof suite's monitor log was empty.

The [consumer experiments](bench/consumers/README.md),
[former PCS measurements](data/turbo_applications_20261221.json) and
[intermediate PCS run](data/turbo_pcs_stream_20261221.json) document
how the output layout changed before the 0.4.5 run.

## Two local OT endpoints on one core

The [driver](bench/local_ot_pairs/compare.cpp) times a complete repeated batch from
fresh supplied base correlations to hashed outputs for both parties.
A single process pinned to CPU 15 runs both endpoints over a local
coproto socket. It awaits both in-place Silent OT calls, hashes both
sender messages and the selected receiver message and packs the
choices. All recurring local communication, including the interactive
chosen-block seed exchange, is inside the clock. We exclude initial
configuration, provisioning of base correlations, network transport
and checking. The check compares every selected message in every
warmup and timed batch. This timing differs from both the sender-only
benchmark and the buffering-socket benchmark with separate clocks.

The November libOTe revision that merged chosen-block support is
[803e6763](https://github.com/osu-crypto/libOTe/commit/803e6763916563f6990a417a778cc8aaa40d63b8)
with SPIN `f2010e03` (T128S19 at both sizes). The December build is
`ee95bcf9` with Turbo SPIN `95041074`. Both use cryptoTools `f30c7e8d`,
GCC 15.2 Release, VAES, AVX-512 and one worker per endpoint on the same
core. The BA and binary RM code sources and noise configurator in
`libOTe/Tools/BlkAccCode` and `libOTe/TwoChooseOne/ConfigureCode.h`
are identical across these revisions. Their before/after timings
measure the combined effect of the software changes around those
codes. SPIN changes both the code and its integration.

Each implementation keeps its own parameters. The CSV gives the noise
vector length, partition count, leaves, supplied base counts and local
socket bytes. The regular BA-3 and Turbo SPIN paths have the same
tree geometry and base counts. BinaryBAA uses the Reed–Muller
constituent, requests its own geometry and jointly samples a seed per
batch. Neither the Golay encoding-only benchmark nor the projection
in the chosen-block paper is an integrated OT baseline.

To reproduce, create separate source directories `source` (November)
and `../libreview/source` (December) relative to a clean campaign
directory. Build each frontend with the flags above in
`out/build/linux` using the Unix Makefiles generator. Place
[link.py](bench/local_ot_pairs/link.py), [compare.cpp](bench/local_ot_pairs/compare.cpp),
[locks](bench/locks) and [measure.sh](bench/local_ot_pairs/measure.sh)
in the campaign directory. Create
`bin/` and run `python3 link.py`. The driver hashes the old and
current source snapshots (`old.tgz`, `oldspin.tgz`, `spin.tgz`) and
cryptoTools (`ct.tgz`) alongside the binaries. Run
`bash measure.sh check` and then `bash measure.sh`. Do not overlap runs.

The [96 process records](data/local_ot_pairs_v045.csv) each summarize
21 timed batches after five warmups. The three passes vary case order
and reverse the build order on the second pass. The total is the
median of the three process medians of elapsed time. Phase medians
are separate. The final column identifies the original process CSV by
SHA-256. All 2,496 batches in the timing campaign passed, including
warmups. There were 16 additional six-batch smoke tests.

The verified off-host archive `output/peach-ba-comparison/pair.tar.zst`
(SHA-256 `8d2b7a5a4e51bb09af6e29888cc05c6f9ba1524a554314365be93b86e04c9ef8`) retains both sources, dependencies, build settings,
generated code, libraries, binaries, scripts, samples, logs and manifest.
The December build also uses the OT review archive above. Regenerate
machine-specific paths and test data from the driver seeds.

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
