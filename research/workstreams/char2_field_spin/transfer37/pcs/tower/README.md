# Native GF256 input and row folding in Hypercat

The [full results](results.txt) compare five implementations on the same 512 MiB of field evaluations. The matrix contains 2^25 elements and the encoded matrix is 1 GiB. The commitment, evaluation point, claimed value and proof syntax for a given code and length stay fixed across implementations. The test uses one random testing fold and one evaluation fold. It uses the [previous PCS setup](../README.md) including 527 GF256 queries or 2,045 Turbo SPIN queries, with the same scope and limitations on the conditional testing target.

## Results on Peach

| K | Input and encoder | Commit ms | Open ms | Paired total ms | Proof MiB |
|---|---|---:|---:|---:|---:|
| 2^16 | Original GF256 (gf) | 273.95 | 130.47 | 404.39 | 6.219 |
| | B128 GF256, paired (t1) | 274.11 | 53.16 | 328.21 | 6.219 |
| | Tower GF256 (t10) | 216.91 | 92.65 | 309.51 | 6.219 |
| | Original SPIN (spin) | 204.15 | 137.66 | 341.78 | 18.164 |
| | B128 SPIN, paired (fastspin) | 204.21 | 58.45 | 262.66 | 18.164 |
| 2^18 | Original GF256 | 277.38 | 141.47 | 418.53 | 9.175 |
| | B128 GF256, paired | 276.64 | 47.83 | 324.58 | 9.175 |
| | Tower GF256 | 217.90 | 95.55 | 313.53 | 9.175 |
| | Original SPIN | 205.53 | 142.40 | 347.84 | 12.433 |
| | B128 SPIN, paired | 205.40 | 50.47 | 255.80 | 12.433 |
| 2^20 | Original GF256 | 451.34 | 161.81 | 613.64 | 32.435 |
| | B128 GF256, paired | 451.03 | 62.14 | 513.08 | 32.435 |
| | Tower GF256 | 388.12 | 106.30 | 493.31 | 32.435 |
| | Original SPIN | 401.60 | 163.01 | 564.66 | 33.567 |
| | B128 SPIN, paired | 402.57 | 63.48 | 465.80 | 33.567 |

**Which path to use.** At K = 2^16 the tower saved 57.2 ms of commitment versus t1, then spent 39.5 ms more per opening. Its 18.7 ms paired total advantage assumes a native input. The measured one-off conversion of an existing B128 matrix took 51.7 ms, outside that timer. Use t1 for an existing B128 producer. With native input and one opening, use t10. For two or more openings the t1 timings are attractive if the canonical evaluations are already available. A repeated-opening workload with different points was not measured. The 2^16 paired totals for t10 ranged from 305.8 to 309.6 ms across passes, versus 326.7 to 328.5 ms for t1.

All 180 measured proofs decoded and verified. The 45 warmups also checked transcript continuation and rejected an altered column and trailing data. Within each code and length, all matched trials had identical roots and BLAKE3 hashes of the complete serialized openings. The claim was the same across both codes and all lengths. This comparison uses B128 evaluations throughout. Packed Boolean SPIN has a different application workload.

**Next experiment.** Test a real upstream producer with a typed native tower buffer. Compare one versus multiple openings on different points and include any added upstream arithmetic or storage. The next folding target is the roughly 40 ms gap to the paired B128 kernel at K = 2^16.

## What changes in the field representation

Write X for the polynomial generator of Hypercat's B128 field. The byte subfield is Hypercat's AES-field embedding. Byte i in the native representation multiplies X^i, for i from 0 to 15. The [existing basis constructor](../pcs37.rs) inverts the binary expansion matrix, checks its rank and tests all 128 unit vectors. This constructs the extension in the existing field. There is no new modulus to sample. Each GF256 multiplier acts on all sixteen bytes independently.

The native path takes tower words from the caller and passes them straight to the aligned row encoder. Encoded symbols stay in the existing native wire layout. Transcript coefficients, folded messages, the claimed evaluation and the verifier API retain Hypercat's polynomial basis. The benchmark fixture first generates the common polynomial-basis data, evaluates the claim independently, then converts the data in place once outside the native timer. The fixture column records that cost separately. A caller starting with polynomial-basis data must account for it. No path here measures an upstream prover generating tower data.

For a coefficient c constant across a row, the multiplication matrix has columns equal to the tower coordinates of c X^j. [fold.h](fold.h) generates the powers with a left shift and conditional XOR by 0x87 on overflow. Four matrices fit one 64-record basis transform. Each encoded key occupies 256 bytes. Preparing both sets uses one reusable array of at most 128 KiB and is timed inside the opening. Converting the two completed K-element messages back to B128 touches 2, 8 or 32 MiB. The original verifier still converts opened columns and re-encodes the two messages.

## Scheduling the multiplication

The [assembly generator](emit.py) factors the 16 cyclic diagonals into four groups. For g in {0,4,8,12} and h in {0,1,2,3}, key byte j is the matrix entry at row j−g and column j+h modulo 16. Multiply it by byte j+h of the input, sum over h and rotate the partial down by g bytes. At output i the four groups cover all sixteen input coordinates exactly once.

The selected t10 kernel broadcasts the sixteen diagonals into zmm0–15. It keeps four input rotations in zmm16–19, four sums in zmm20–23 and two banks of four products in zmm24–31. Its four-vector loop uses 64 GFNI multiplies for 16 elements. It updates a 16 KiB output tile through all input rows, separately for each fold. At the earlier observed one ZMM multiply per cycle the GFNI-only budget is eight cycles per input for both folds, about 59.7 ms at 4.5 GHz. This omits shifts, shuffles, XOR, memory and conversion. The linked loop was checked for stack accesses.

The initial K = 2^16 screens covered conversion in short tiles followed by paired carryless multiplication (t2), intrinsic schedules with 4/8/16 KiB tiles and one or two vectors (t3–8), and assembly schedules (t9–14). Two or four vectors update 16 KiB in t9–10 or 32 KiB in t13–14. Deferring rotations with four separate 4 KiB partials (t11–12) increased accumulator traffic. K = 2^16 was used in selection. The larger lengths were held for confirmation.

## The faster polynomial-basis control

The t1 and fastspin paths use the same joint fold. A 32-vector tile holds 128 input elements per row. Both dot products share input loads. Each keeps the low, cross and high carryless products in separate accumulators until the last row. Reduction modulo X^128 + X^7 + X^2 + X + 1 is linear, so a single final reduction per output suffices. The two sets of accumulators occupy 12 KiB. The public evaluation weights can be prepared early. Absorbing the messages in the original order keeps the transcript unchanged.

## Reproduction

[suite.sh](suite.sh) ran one benchmark at a time on Peach CPU 2 with boost off, a 4.5 GHz limit, GCC 15.2 and Rust 1.96. Three process passes varied arm and length order, with one validation warmup and four measured trials per process. Payload, code plans and evaluation point are fixed. Each pass and trial uses a distinct transcript domain. [report.py](report.py) takes the median within each pass, then across passes. The total is computed per trial before aggregation. Commit includes encoding, hashing and parents. Open includes both folds, transcript, evaluation check, gather and Merkle authentication. Serialization, decoding and verification have separate timers.

The [overlay](tower.py) applies after [the prior adapter](../prepare.py). The benchmark specializes field input to the listed shapes. In particular, the native path must receive tower words for both commit and prove. The verifier expects canonical field messages. The fixture layout hook is a benchmark convenience. A production API should distinguish the two input representations with separate types.

Run [repeat.sh](repeat.sh) with the same clones and three archived inputs as [the parent](../repeat.sh). It runs the final comparison. The pilot, grid and schedule logs are additional exploratory evidence. The combined replay script was syntax checked and the constituent commands ran individually. Regeneration matched the measured source overlay and assembly. The [private record](C:/Users/peter/.codex/artifacts/permute_conv/tower37-peach-B0NnBMWD/RESTORE.md) lists the checked dependencies and hashes.
