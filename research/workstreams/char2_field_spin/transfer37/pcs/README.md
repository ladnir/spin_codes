# Hypercat Brakedown on Peach with the 37% encoder

For 512 MiB of B128 evaluations, use GF256 at K = 2^16 when opening size matters. Its 6.22 MiB opening is half the size of the smallest tested Turbo SPIN opening. Turbo SPIN at K = 2^16 was the fastest field prover. Its K = 2^18 alternative saved 5.74 MiB for about 7 ms more. Both encoders run at rate 1/2.

## Complete operations on one core

| K | Row code | Commit ms | Open ms | Paired sum ms | Opening MiB | Verify ms |
|---|---|---:|---:|---:|---:|---:|
| 2^16 | GF256 | 279.73 | 130.55 | 410.33 | 6.223 | 5.96 |
| 2^16 | Turbo SPIN | 203.83 | 137.10 | 340.92 | 18.172 | 13.78 |
| 2^18 | GF256 | 283.43 | 141.48 | 424.62 | 9.176 | 10.15 |
| 2^18 | Turbo SPIN | 205.37 | 142.58 | 347.95 | 12.432 | 11.07 |
| 2^20 | GF256 | 457.67 | 162.03 | 619.37 | 32.435 | 32.05 |
| 2^20 | Turbo SPIN | 400.60 | 163.31 | 562.61 | 33.567 | 33.04 |

The matched arms use the same 2^25 full B128 evaluations, 25-variable point and independently evaluated claim. Each matrix has 512, 128 or 32 field rows. The number of full B128 symbols in a row is K. Every run retains 1 GiB of encoded rows.

**Boolean workload.** The original NaturalSpinPcs packs 2^32 Boolean evaluations into the same bytes. Its point has 32 coordinates and its joint binary fold is faster. This is a different polynomial. These numbers describe what a Boolean application can already do.

| K | Packed SPIN commit ms | Open ms | Paired sum ms | Opening MiB | Verify ms |
|---|---:|---:|---:|---:|---:|
| 2^16 | 201.90 | 76.29 | 278.35 | 18.156 | 16.00 |
| 2^18 | 203.25 | 72.72 | 275.89 | 12.435 | 10.20 |
| 2^20 | 400.38 | 82.42 | 482.80 | 33.567 | 32.36 |

## Interpretation

The verifier requests 527 columns for GF256 and 2,045 for SPIN with replacement. The wire includes two full folded vectors, deduplicated columns, Merkle siblings and three eight-byte lengths. At K = 2^16 the folds consume 2 MiB. At K = 2^20 the folds alone consume 32 MiB. The absolute saving from fewer queries dropped from 11.95 to 1.13 MiB over those lengths.

At K = 2^16 the GF256 commitment spent 141.46 ms in encoding, including 66.91 ms converting the canonical input basis. SPIN spent 65.83 ms. Both spent about 138 ms hashing leaves and parents. Conversion accounts for roughly 88% of the commitment gap. Its timer runs inside each row call, so subtracting it leaves the cache state after conversion. A native-input speedup must be measured with the real producer and folds.

A simple latency model adds the transmission time of one uncompressed opening to the paired prover time. GF256 at K = 2^16 breaks even with SPIN at that length at 1.44 Gbit/s. Against SPIN at K = 2^18 the crossover is 0.835 Gbit/s. At 1 Gbit/s the latter comparison gives 463 versus 452 ms. This excludes overlap, serialization, parsing, verification, transport overhead and latency.

## Integration and checks

[prepare.py](prepare.py) adapts a pinned, isolated Hypercat checkout for the three measured shapes. [pcs37.rs](pcs37.rs) implements the LinearCode adapter and calls Hypercat's actual commit, prove, write, read and verify APIs. [gf37.cpp](gf37.cpp) uses cached outer 30 and scanPad1 at the two smaller lengths, and produceTile3 and lane2 at the largest. Both SPIN arms use generated AVX-512 and Fresh stores. All arms hash retained rows using the same Hypercat sweep for the two longer columns and direct loads for 32 records. The generic field arm uses the same native gather as the packed path. The benchmark overlay specializes the library for these cases. It does not change either production checkout.

The byte at position i is the coefficient of X^i over the AES subfield embedded by Hypercat's B8 to B128 conversion. Setup inverts the resulting binary matrix and checks both transforms on all 128 basis vectors. GFNI applies it to 64 records at once. The commitment includes conversion into byte coordinates and authenticates the native striped output. Folded messages use canonical B128. Verification re-encodes both folds, translates their outputs and decodes authenticated columns for dot products while keeping the original wire bytes in the transcript. Every GF plan passes an independent native dense comparison before timing.

Both configurations use one random test fold and one evaluation fold. [report.py](report.py) checks the minimal draw counts by integer arithmetic under the [conditional fixed-matrix model](../../../../paper/pcs.tex) with the 37% and 10% distance floors. This parameter choice excludes setup failure and composition of the commitment and Fiat–Shamir steps. The deterministic setup fixtures do not have individual distance certificates. The [GF audit](C:/Users/peter/.codex/artifacts/permute_conv/audit37-20261219/AUDIT.md) and [SPIN bounds](../../../../../spin/RS8.md#certificate-scope) cover these lengths under their respective setup assumptions.

## Measurement and replay

Peach Ryzen 9 7950X CPU 2, 4.5 GHz limit, boost off, one Rayon worker, GCC 15.2, Rust 1.96. Serial [suite](suite.sh) with three process passes, cyclic row length and arm order, one warmup and five measured calls per process. Each arm uses one plan and fixed payload across all passes. Each trial varies the transcript domain. [Results](results.txt) give medians within pass then across passes. Paired sums are computed before taking medians. Commit includes encoding, leaf and parent hashing. Open includes transcript, folds, evaluation check, column gather and authentication. Timers separate serialization, parsing and verification. Setup, allocation of reusable buffers and independent evaluation of the supplied claim precede the clock.

All 135 timed proofs decoded and verified. The 27 warmups checked matching transcript continuations, rejection of an altered column and rejection of trailing bytes. The report checks all wire lengths and matches binary commitment roots between field and packed arms. The pilot's streaming SPIN wrapper lacked Fresh. Its K = 2^16 field encoding took 177 ms in the screen. Using that as the baseline would reverse the comparison.

Run [repeat.sh](repeat.sh) on a compatible Linux host with the two Git repositories (permute_conv then hypercat) followed by the outer, coset timing and spacing records. Use the cached Cargo dependencies in Cargo.pcs.lock. The script pins both libraries and verifies all three records. The individual stages ran on Peach. The combined driver was syntax checked and the consolidated overlay reproduced all six measured files byte for byte. The [private record](C:/Users/peter/.codex/artifacts/permute_conv/pcs37-peach-KtUeMJrW/RESTORE.md) preserves the logs, assembly and hashes.

**Next experiment.** Test a GF256-native upstream representation at K = 2^16. Charge the producer, both folds and all basis conversions to the same pipeline. Preserve agreement on the original B128 polynomial and include the K = 2^18 SPIN field control.
