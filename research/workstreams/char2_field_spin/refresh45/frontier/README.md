# A rate-half 43.8% encoder on Peach

The [follow-up optimization](drive/README.md) keeps this map and measures 4.248 ms against 5.423 ms for carry3 in the same executable. The original design comparison follows.

The 512-region GF(2^16) design with 64 state records is the strongest new candidate. At K = 2^20, repeated encodes took 5.72 ms against 2.89 ms for the 37% control and 6.78 ms for 45%. Rotating encoders after every call put it slightly above twice the 37% time. Keep both measurements. None of these timings includes a commitment or a basis conversion.

## Matched timings

Peach CPU 2, Ryzen 7950X, 4.5 GHz limit, GCC 15.2 with -O3 -march=znver4. All rows encode 16 MiB into 32 MiB without puncturing. The input is regenerated before each call. Allocation, setup, input generation and reference checks are outside the timer. One thread runs one encoder at a time.

| Distance lower bound | Field bits | State | Repeated ms | Ratio | Rotating ms | Ratio |
|---|---:|---:|---:|---:|---:|---:|
| 37% control | 8 | | 2.891 | 1 | 3.804 | 1 |
| 43.1% | 16 | 32 | 5.777 | 1.998 | 7.549 | 1.985 |
| 43.8% | 16 | 64 | 5.723 | 1.980 | 7.824 | 2.057 |
| 45% control | 32 | 64 | 6.780 | 2.345 | 8.614 | 2.265 |

[match.cpp](match.cpp) uses the same binary in both runs. Each cell is the median of six medians from seeds 113, 271 and 577 in two allocation orders. Each median uses 32 calls after eight warmups. Repeated runs finish one encoder's block before switching. Rotating runs cycle through all four encoders with changing order. Ratios divide the displayed workload's unrounded medians by the corresponding 37% median. Neither mode flushes caches. Rotating is a sensitivity test for switching plans. The slower absolute times are consistent with reduced reuse, though these runs do not identify a particular cache bottleneck.

The two 16-bit implementations differ by less than 1% in repeated mode. Individual 43.8% block medians range from 5.37 to 5.74 ms. Standalone schedule sweeps gave 6.23 then 5.97 ms for the same carry3 kernel and 5.91 then 6.03 ms for 43.1% carry2. The matched test uses those two fixed schedules, carry3 for 45%, and the existing lane2 path for 37%. The data support roughly twice the 37% time. They do not establish a consistent sub-2× result or a reliable speed win from halving state.

## Map and distance

Use [the RS[4,2] proof](../README.md#proof) with q = 65536, N = 2^21 records and eight lanes over this field per record. For O regions put R = N/O. Each of R input groups is encoded by RS[O,O/2]. For O = 512 the nodes are the two roots of y² + y = x for each byte x. Write the source as p(x) + y r(x) with both degrees below 128. This spans all polynomials of degree below 256 in y since the basis has distinct leading degrees. For O = 256 evaluate p(x) alone on the byte nodes. Independently scale each evaluation by a uniform nonzero field element. Apply an independent uniform permutation of R records in each region.

For packet width W and state s = W/2, take A to be W/4 copies of RS[4,2] on byte nodes 0 through 3. Keep the state Q across every packet and region, starting from zero. Emit X + A Q and replace Q by D₂ H D₁ (Q + Aᵀ X). Here H interpolates from nodes 0 through s−1 to s through 2s−1. Each new diagonal entry is independently uniform nonzero in GF(2^16), independent also of the outer draws. Sample the map once for all messages. The support of every nonzero lane lies inside the record support, and a scalar word can occupy one lane. Thus the minimum record distance equals the scalar distance.

The same interpolation and rank arguments apply over the smaller field. Specifically, use β = q^O/(q−1)^(O/2) for an active outer group and point cap (q−1)^−s for the nonzero refresh. The four degree-four local marks in the parent proof use the new q. Raise each marked polynomial to W/4 copies, form its packet transfer M with the same normalization and zero the off-diagonal constant terms. For r active groups set

    T_r = [x^r] M(x)^(R/W) / binom(R,r).

The contribution is bounded by

    binom(R,r) (β^r / ((q−1) z^D))^α (1,0) T_r^O (1,1)ᵀ.

Both replays include r = R. There is no separate dense-tail estimate. The grid only proposes admissible parameters per r. A positive residual for one proposal gives no counterexample. For the experiment in each row the probability that any nonzero word has weight at most D is below 2^-128.

| O | W | s | Minimum records | Relative bound | log₂ upper bound, directed | log₂ upper bound, Arb |
|---:|---:|---:|---:|---:|---:|---:|
| 512 | 128 | 64 | 918,553 | >43.8% | −216.911 | −216.911 |
| 512 | 64 | 32 | 903,873 | >43.1% | −244.495 | −244.495 |
| 256 | 128 | 64 | 901,776 | >43% | −153.817 | |
| 256 | 64 | 32 | 880,804 | >42% | −162.877 | |

These are lower bounds under ideal sampling. The MT benchmark seeds are fixtures with no individual distance certificate. The leading terms for the 512-region designs come from a single active group. At 43.8% the full-group term has log₂ bound about −588. The two arithmetic checks share the mathematical argument. [certify.py](certify.py) uses exact MDS enumerators, ceiling dyadic powers, integer polynomial products and positive upward rounding. [interval.py](interval.py) uses closed local enumerators, untruncated Arb polynomials, an independent grid and a direct singleton calculation.

Run serially from here with Python 3.14 and python-flint 0.9.0. Only the four listed inputs are claimed.

~~~powershell
if ((Get-PSDrive C).Free -lt 21GB) { throw 'Storage guard' }
python -B certify.py 512 128 4380
python -B certify.py 512 64 4310
python -B certify.py 256 128 4300
python -B certify.py 256 64 4200
python -B interval.py 128
python -B interval.py 64
~~~

## Circuit and checks

Write a multiplier as a + b u with u² = u + 0x20 over the AES byte field. Applied to x + y u, the two bytes are a x + 0x20 b y and (a+b)y + b x. [packed16.h](packed16.h) stores the four bytes (a, a+b, 0x20 b, b). For four records [emit16.py](emit16.py) broadcasts 16 key bytes, shuffles the keys twice, swaps each input byte pair and uses two GFNI products and an XOR. Across the two million outer scalars and equally many refresh scalars the packed tables shrink from 36 to 16 MiB. Scratch stays at 16 MiB and the route at 4 MiB.

[measure.cpp](measure.cpp) checks carry2, carry3 and carry0 against [dense.h](dense.h) on a small fixture and full-sized words for all three seeds. The reference evaluates the outer directly and uses dense Lagrange interpolation for the inner. Its 32-bit tower multiplication by an element of the 16-bit subfield acts independently on each half. Every warmup and timed schedule sweep compares full outputs outside the timer. The four-way matched runs compare final record tags to those logs on overlapping inputs and between allocation orders. They do not repeat whole-buffer comparisons during the matched blocks.

The 256-region design drops the final quadratic butterfly but doubles the region to 8192 records. Its scratch layout places two adjacent cache lines per group of eight. Fixing the old prefetch stride improved 32-state time from 7.81 to 6.83 ms and 64-state time from 8.20 to 7.39 ms in standalone sweeps. Both still lose to the 512-region designs. The initial sweep used 21 calls per seed and the corrected sweep used 19. These are best schedule medians from separate sweeps.

A floating [screen](../screen.py) at 40% with O = 512, W = 128 and local (length,dimension) in {(4,1),(8,2),(16,4),(8,3),(16,6)} left positive bounds in the middle range. For example (8,3) gave about +11,478 bits at r = 1700 with regional=2, bits=16 and m=16. This is an unsuccessful parameter search. It gives no upper bound on distance.

Next test two-byte keys with on-the-fly expansion against the four-byte representation on both 512-region scans. That would save 8 MiB of key traffic per encode at the cost of extra byte arithmetic. Compare repeated and rotating runs before spending more distance on a smaller state.

## Reproduction and retention

The off-host [manifest](C:/Users/peter/.codex/artifacts/permute_conv/codesign-peach-KkhJorSK/result.sha256) has SHA256 4e1ec0792e456e8c9fcdc00581387f19cb0a1cf6b7cc935b40d448fbd3c82d58. The 86 files total 389,193 bytes, including pilot and original generators, source, scripts, host information, logs and hashes. [verify.py](verify.py) checks 85 manifest entries, the 16 inherited 37% dependencies in the prior durable artifacts, 99 Git source entries and 13 regenerated assembly files. It repeats the matched tag and median checks. Run from this directory with the same storage guard.

~~~powershell
python -B verify.py C:/Users/peter/.codex/artifacts/permute_conv/codesign-peach-KkhJorSK
~~~

To rebuild in fresh Peach scratch, copy the preserved source files and scripts. Restore the inherited 37% files to their named paths from the archives in verify.py and export the pinned Git subtree into source. Copy guard.sh, main.cpp, field.h, kernels.h, oracle.h and the files from push into large. Run each command to completion before starting the next.

~~~bash
bash run.sh aligned 19 256_64 256_128
bash run.sh second 31 512_64 512_128
bash control.sh
(cd large && bash final.sh same 21 dense)
bash match.sh
~~~

For the earlier first sweep, use original/emit16.py in place of emit16.py with bash run.sh first 21 512_128 512_64 256_128 256_64. Regenerate assembly, reference includes, objects and binaries from source. Peach scratch was removed after verification.
