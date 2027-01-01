# Same-map GF(256) forward experiments

The [hardware model and assembly study](roof/README.md) follow these initial trials. The study includes the register schedules, native counters, second-seed timing validation and reproduction driver.

This directory tests scheduling and stores for the half-rate, four-row Toeplitz, independent-record h4 encoder. It uses the benchmark plan and dense reference at f0656bf4b8807ee942fb04fe41d064578b642fe6. The prefix of hd_grouped_forward.cpp is checked at build time. These experiments retain each logical coordinate, its sampled route, the ordered refresh sequence and native output order. The scope is contiguous, disjoint, 64-byte aligned buffers and K in the test matrix. There is no production dispatch change.

## Reproduction

On a quiet Linux host with GCC 15, AVX-512 and GFNI, start at the repository root. Use only one benchmark at any time. If an existing clean checkout of the pinned source is available, set SRC to its spin/experiments/char2_field_spin folder and skip the archive step. Keep at least 20 GiB free, including output and scratch.

~~~bash
set -euo pipefail
export A="$PWD/research/workstreams/char2_field_spin/transfer37"
work=$(mktemp -d /var/tmp/transfer37.XXXXXXXX)
export SRC="$work/source"
mkdir "$SRC"
git archive f0656bf4b8807ee942fb04fe41d064578b642fe6 spin/experiments/char2_field_spin |
    tar -xf - --strip-components=3 -C "$SRC"
cd "$work"
bash "$A/build.sh" wide
CPU=2 timeout 300 bash "$A/run.sh" wide final.in | tee wide.log
python3 -B "$A/verify.py" wide.log
~~~

Keep the source revision, scripts, build and environment information, log and checksums off-host before discarding scratch. The compiled binaries can be regenerated.

For AVX2 with GFNI substitute split for wide. The split.h compatibility layer executes the old four-record operations as two 256-bit halves. It exists to provide a correctness control on machines without AVX-512. Its stack traffic makes it a poor estimate of the old native AVX-512 speed. To exercise the four-record candidate logic through that layer, build testwide and invoke run.sh with testwide and testwide.in. Compare the check lines to the split run. This does not test native AVX-512 instruction execution.

## Reading the results

Input lines specify log2 K, seed, fresh flag, timed repetitions, passes, base-36 variant IDs and initial pass number. The runner uses three warmups. Each run line contains K, plane count, pass, decimal variant ID, timed repetitions, median, p10, p90, full output checksum and sampled output accumulator. Times are in ms. The verifier checks the requested runs, the four full-length archived digests, and checksums across variants and passes.

Standalone calls regenerate the input before each timer using the archived non-temporal producer. Fresh runs process a contiguous 512 MiB input into a retained 1 GiB matrix. Successive planes have disjoint input and output addresses, with one plan and reusable scratch. The same allocation is swept again for each sample. Timings include the store fences and exclude setup, input generation, allocation, comparison, hashing and opening. They measure the encoding component only.

| ID | Change |
|---|---|
| 0 | Original grouped outer and inner, streaming |
| 5 | FFT in eight-value leaves and fixed-width inner, process each SIMD part through all four cosets |
| 16 (g) | Same as 5, schedule both halves of each group of four output cache lines together |
| 17 (h) | As 16, reuse half the scratch with cached outer stores and no next-region prefetch |
| 20 (k) | As 16, take feedback directly from routed inputs |
| 21 (l) | New outer only |
| 22 (m) | New interleaved inner only |

The other variants in schedule.h and trial.h are diagnostic controls. The alternative feedback is identical since C A = 0 and Y = X + A Q imply C Y = C X. The half-scratch schedule carries the state across the two cosets. Record routing remains individual. Combining four adjacent logical records into one random routing decision would change the map.

## Local results and limitations

The December 31 run used WSL, Core i7-13700H, CPU 2, GCC 15.2 and AVX2 with GFNI. The figures below are medians of three pass medians. Each standalone pass used 51 calls at K = 2^20 and 101 calls at K = 2^17. Each matrix pass timed five whole sweeps. The order was forward, reversed, then rotated. All 51 reference comparisons and 57 timing rows passed verification. The testwide build matched every reference check. The native wide build compiled. The configured remote hosts timed out, so this run cannot establish a 3 ms result on Peach.

| Mode | Control 0 | Variant 16 | Variant 20 |
|---|---:|---:|---:|
| Standalone, K = 2^17 | 1.873 | 0.872 | 0.893 |
| Standalone, K = 2^20 | 15.450 | 7.803 | 7.433 |
| 256 fresh planes, K = 2^17 | 494.21 | 229.93 | 223.08 |
| 32 fresh planes, K = 2^20 | 501.50 | 242.87 | 246.36 |

Timing noise prevents a firm choice between 16 and 20. At K = 2^17 variant 20's three fresh medians were 223.08, 308.50 and 221.54 ms. The more informative local comparison is variant 5 versus 16. They perform the same arithmetic. The latter finishes cache lines sooner, reducing the fresh median from 312.19 to 229.93 ms at K = 2^17. The native AVX-512 kernel already fills an entire line per store. Variants 5 and 16 therefore have the same logical schedule at that width. The native comparison follows below. An additional word-offset trial encountered competing CPU jobs and was stopped and excluded.

## Peach follow-up, December 31

Peach ran the wide build on a Ryzen 9 7950X, CPU 2, boost disabled, with GCC 15.2. The original grouped kernel won the first comparison. At K = 2^20 the control took 3.753 ms, outer replacement alone 4.536 ms, inner replacement alone 4.265 ms and variant 20 took 5.010 ms. On 256 fresh small planes variant 20 took 156.06 ms against 121.98 ms. On 32 large planes it took 165.71 ms against 121.83 ms. The AVX2 comparison does not predict the native result.

The final comparison keeps the original outer arithmetic. To reproduce it, use the same SRC, A and work from the reproduction section, after the previous run has finished. The three files under peach replace the first suite's headers and input list in a separate directory. Variant IDs below apply only to this suite.

~~~bash
mkdir "$work/peach" "$work/peach-run"
cp "$A"/{bench.cpp,build.sh,run.sh,split.h,verify.py} "$work/peach/"
cp "$A"/peach/{schedule.h,trial.h,final.in} "$work/peach/"
export A="$work/peach"
cd "$work/peach-run"
bash "$A/build.sh" wide
CPU=2 timeout 300 bash "$A/run.sh" wide final.in | tee wide.log
python3 -B "$A/verify.py" wide.log
~~~

| ID | Scratch stores | Tile groups | Inner | Output stores |
|---|---|---:|---|---|
| 0 | streaming | 64 | original | streaming |
| 1 | streaming | 64 | word offsets | streaming |
| 2 | streaming | 32 | original | streaming |
| 3 | streaming | 32 | word offsets | streaming |
| 4 | cached | 64 | original | streaming |
| 5 | cached | 4 | original | streaming |
| 6 | cached | 4 | word offsets | streaming |
| 7 | streaming | 64 | word offsets | cached |

The alternative inner stores route index i as 2i and addresses the same record at byte offset 8(2i). Its 16-bit entries require at most 32768 rows. The trial changes the table in place outside the timer and restores it after use. Only use this with an exclusively owned plan. The scan also changes the last region's prefetch to target itself. Timing differences with the original inner include the scan's code generation and prefetch behavior.

| Mode | Control (ms) | Selected ID | Selected (ms) | Time saved |
|---|---:|---:|---:|---:|
| Standalone, K = 2^17 | 0.4737 | 7 | 0.4496 | 5.1% |
| Standalone, K = 2^20 | 3.7568 | 3 | 3.6528 | 2.8% |
| 256 fresh planes, K = 2^17 | 120.614 | 5 | 108.894 | 9.7% |
| 32 fresh planes, K = 2^20 | 122.281 | 3 | 116.703 | 4.6% |

These are medians of five pass medians for standalone (121 or 81 calls) and three for fresh (seven sweeps). Each row picks the fastest tested variant for that mode. All 40 dense comparisons and 80 timed rows verified. At K = 2^20, IDs 1 and 2 took 3.667 and 3.737 ms standalone. The smaller tile contributed little. The fresh control varied from 122.25 to 126.32 ms. An earlier build with a separate offset table saw only a 2.2% large-plane saving. At K = 2^17, ID 4 already reached 109.443 ms fresh. ID 7 regressed to 155.623 ms fresh despite winning standalone. Keep streaming final writes for the retained matrix.

These are encoder-only measurements for the pinned map. The large standalone timing needs another 17.9% reduction to reach 3 ms. For PCS, test intermediate plane sizes with cached scratch, then include the next consumer in the timer before choosing a store policy.
