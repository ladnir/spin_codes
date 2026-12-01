# Silent OT paper numbers (Turbo SPIN, 2026-12-01)

The abstract, introduction, PCG section and Appendix `app:pcg-details` use one
campaign on libOTe master `1acd63e3` (PR 210: stationary VAES leaf refresh) with
Turbo SPIN 0.4.4 (spin_codes `79d45b7f`, `spin::Parameters::PacketRs8T64`). It
replaces the regular-noise BCH--IMT campaign (89.0 million OTs/s), the stationary
campaign in `STATIONARY_OT_PERFORMANCE.md`, and the 2026-11-30 Turbo campaign on
libOTe `35cce534`, which predated the stationary kernel.

Headlines (sender only, streaming stores):
- Regular, K = 2^18: **1.290 ms, 203.2 million hashed OTs/s**. K = 2^20: 6.400 ms, 163.8 million.
- Stationary, K = 2^15..2^17: **218.5-218.8 million**. K = 2^18: 1.334 ms, 196.5 million.
- Bytes the sender transmits per batch: stationary 5,000 from K = 2^15; regular
  41,088 at 2^15 rising to 61,568 at 2^20.

## Scope

- Semi-honest Silent OT, MultType::Spin, packed choices.
- Regular noise uses Turbo's full seeded setup. K = 2^14, 2^16, 2^18 and 2^20 are
  certified lengths; 2^13, 2^15 and 2^17 are use, not proof. 128 partitions; base
  OTs per batch grow with tree depth (896 at 2^13 to 1792 at 2^20).
- Stationary noise uses `SetupMode::BankedHeuristic`: a heuristic family outside
  the distance certificates. 312 trees (320/336 at 2^14/2^13); 312 base VOLEs per
  batch; cached leaf seeds 1 MiB per party at 2^15, 8 MiB at 2^18, 32 MiB at 2^20.
- The noise configurator's effective-distance value 0.25 is a tuning input, not
  a certificate.
- Timed: tree expansion (or fresh leaves), compression (and code refresh), hashing
  both sender messages, and routine allocation or enqueueing inside those calls.
  Untimed: setup, base-correlation generation, workspace and output allocation,
  transport, and output consumption (except in the labelled scan control).
- Sender-only runs release the receiver after an untimed correctness check. Paired
  runs alternate both parties on one core and report both.
- Wire bytes come from a separate binary with a one-line print of the sender's
  per-batch outbound buffer size (uncommitted bench patch, see `bench/paperot.sh`).

## Measurement

Ryzen 9 7950X, `taskset -c 15`, boost disabled, 4.5 GHz cap, userspace governor.
libOTe, cryptoTools and SPIN are built by libOTe's CMake with GCC 15.2.0, Release,
`ENABLE_VAES=ON`, `ENABLE_AVX512=ON`; frontend SHA-256 `04baf3ff…`. Command:
`frontend_libOTe -spinOtBench -trials 101 [-logN n] [-regular] [-nt] [-consume] [-paired]`.
Each process runs 5 warmups and 101 batches; there are three serial processes per
configuration, under the shared benchmark locks after builds were idle. Each
entry is the median of the three process medians. Every process median lies within
3.5% of its entry (the widest is regular streaming at K = 2^18).

`-check` digests (fixed seed) are unchanged from the 2026-11-30 campaign: regular
2^18 `992c4ea0…`, 2^20 `fc5f639b…`; stationary 2^18 `ac434307…`, 2^20 `2e674c0b…`.

Summary with every configuration, the process totals, the wire bytes and the hash
of the raw file: `data/libote_turbo_ot_20261201.json`. Raw per-batch samples stay
on the measurement host at `~/turbo/cmp/paperot2/raw.jsonl`. The driver is
`bench/paperot.sh`.

# Turbo encoder table (Table `tab:turbo-performance`, 2026-11-30)

The table and the 2.84 ms / 214 ms / 0.442 ms headlines come from
`data/turbo_spin043_inplace_transpose_campaign.csv`. The harness
(`bench/turbo_transpose_bench.cpp`, driver `bench/run.sh`) times
`spin::Code::transpose_inplace_bytes` from spin_codes `43fdb2a2` (SPIN 0.4.3),
built with GCC 15.2.0 and `SPIN_TUNE=znver4`. The bench binary's SHA-256 is
`af49515eab6482f5929a94a67bca3e8c61a9967d57a37745dccc0e49e9e7692b`. The protocol is
the same as the earlier campaign (`data/turbo_s22_transpose_campaign.csv`): four
seeds, two passes in opposite order, 5 warmups, then 2001/2001/1001/301/101/31/11
calls. Each entry is the median of 8 process medians, and every process median
lies within 1%.

In-place matters. An out-of-place run (with a separate K-record output buffer) is
5.5% slower at K = 2^20, where the 32 MiB input already fills the LLC. It gives the
same time at SPIN 0.4.2 and 0.4.3, and forcing huge pages changes nothing. The
earlier research harness was also in place.



# Turbo ordinary encoding and encoder comparison (2026-12-01)

`tab:ordinary-encoding`, the Turbo SPIN row of `tab:transposed-comparison`, and the
setup/memory figures in Appendix `app:implementation` come from
`data/turbo_spin044_encoder_comparison_20261201.csv`. The harness is
`bench/cmp_bench.cpp` (driver `bench/cmp.sh`, SPIN 0.4.4 from spin_codes `79d45b7f`,
GCC 15.2.0, `SPIN_TUNE=znver4`, binary SHA-256 `43484cac…`). It uses the comparison
table's protocol: three serial processes per cell, each with 3 warmups and 101 timed
calls on buffers filled once, and setup outside the timer. Modes: `tout` is transposed
with the input preserved and a separate output (the ordinary-encoding table's transposed
row); `tin` is SPIN's native in-place call (the comparison row);
`fwd` is the forward 128-bit encoder with cached stores. Entries are medians of the three
process medians, all within 1%. The `info` mode reported setup times of 0.87 / 3.1 / 13.0 ms,
setup memory of 1.04 / 4.14 / 16.56 MiB and transposed workspace of 2.03 / 8.13 / 34.0 MiB at
K = 2^16 / 2^18 / 2^20.

The non-SPIN rows of the comparison (original and chosen-block BAA, EC, RAA) are the
retained external campaign under the same host, compiler and protocol; only the SPIN
row changed, from the BCH--IMT series to Turbo.
