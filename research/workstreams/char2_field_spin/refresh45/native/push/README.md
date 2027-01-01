# Packed 45% forward scan on Peach

**Use ID 1, carry2.** The three-seed median was 7.024 ms, down 23.85% from 9.223 ms for the intrinsics control. The optimized 37% assembly measured 2.926 ms in the same session. That gives 2.40× at K = 2^20, 1.172 ms above the 2× goal. The last screens clustered around 6.9–7.1 ms. This is a plateau for these schedules, with no claim of a hardware limit. Production dispatch is unchanged.

## Matching tests

The [benchmark](bench.cpp) compares the parent native ID 3 with three implementations of the same map. For each seed it checks the old output against the independent dense oracle, then every variant against that output. All records and lanes matched on a 256-group fixture and three 4,096-group fixtures. Every measured and warmup call also participates in a whole-buffer comparison outside the timer. The 45% theorem still has the [ideal setup assumptions](../../audit/README.md). We use MT test fixtures.

Peach CPU 2, Ryzen 7950X, 4.5 GHz frequency limit, GCC 15.2, -O3 -march=znver4. Both encoders expand 16 MiB to 32 MiB. The 45% order rotates within each pass. Each cell is a median over 25 uninterrupted encodes per seed after six warmups. The [37% control](../control.cpp) ran separately in the same session with 23 calls after six warmups. Both regenerate the same payload outside each timer. All runs were serialized. Allocation, setup, validation and commitment work are excluded.

| Build | 113 | 271 | 577 | Median |
|---|---:|---:|---:|---:|
| Optimized 37% | 2.863 | 2.926 | 2.942 | 2.926 |
| Original 45%, ID 0 | 9.223 | 8.860 | 9.321 | 9.223 |
| Packed, carry2 | 6.775 | 7.024 | 7.070 | 7.024 |
| Packed, carry3 | 7.108 | 7.498 | 7.319 | 7.319 |
| Packed, carry0 | 6.905 | 7.263 | 7.251 | 7.250 |

The producer fell from 4.862 to 3.624 ms and the scan from 4.282 to 3.397 ms. These are median stage readings from separate instrumented passes. The scan includes the clock overhead left after subtracting the timed producer. The short single-seed c2 trial favored carry3 at 6.616 ms. The c3 confirmation reversed that order.

## Implementation

[Packed45](packed45.h) takes the original raw scales and permutations. Supply two packed byte buffers of 9N+64 bytes each, a 2N-byte index buffer, and 64-byte-aligned, disjoint record arrays of K, K and N records for input, scratch and output. Keep the buffers and the byte-field tables alive. Use validated nonzero scalars and permutations as in the parent Plan. The extra key bytes keep the last vector read inside the allocation. The benchmark retains the old setup for comparison. The new hot path consumes 36 MiB of prepared random tables versus 64 MiB before.

The [assembly generator](emit.py) uses explicit registers throughout. Two top FFT bodies hold 31 vectors and one butterfly temporary. The 32nd value uses a fixed slot in the 16 KiB transform workspace. The final two levels transpose four groups, apply the fixed quadratic butterfly, multiply by full GF32 keys and issue eight cached scratch stores. The 16 MiB scratch is reused for the second coset. Carry crosses the coset boundary. Each scan carries 16 ZMMs. It hints the next region at T1 and streams output. The selected schedule applies the first diagonal one block of 16 records behind emission. Carry3 waits another block. Carry0 defers the whole first diagonal. Each variant retains the same late second diagonal.

[Linked inspection](validate.py) found no stack references or calls inside the six assembly loops. The two FFT loops had 254 and 316 instructions, the final butterfly loop 234, and each scan 1,272, including 225 GFNI instructions and 32 VPERMB. These are different trip counts. The scan runs once per 128 output records. The assembly does have ABI saves outside the loops and the FFT workspace remains explicit.

### Nine-byte keys in the original tower

Use the tower basis P=(1,w,u,wu) specified in the [native report](../README.md). Trace to the byte field selects the high byte. The dual basis is U=((w+1)(u+1),u+1,w+1,1). This follows by taking the two quadratic traces in order. A scalar c from P to U has matrix entries Tr(c P_i P_j), and the reverse direction uses Tr(c U_i U_j). Each table needs nine values because the two exponents of the product range from zero to two. A VPERMB expands four adjacent nine-byte keys and byte shuffles select the cyclic diagonals.

D1 uses P to U and D2 uses U to P. The byte interpolation commutes with this basis change. Outer scaling uses P to reversed U, then two masked shuffle/XOR steps convert back to P before the stores. These conversions are timed. The earlier quartic 7+9 sketch would require a different representation. The nine-byte method keeps the existing tower and binary I/O.

## Decisions from the screens

* a1 brought the producer down near 3.97 ms. Non-temporal scratch stores reduced producer time further but slowed the following scan.
* a2 kept the state in registers. The first version barely moved full time. In a3, T1 hints reduced the measured scan from roughly 18.1 to 16.9 cycles/input. The load-queue stall signal fell from about 4.0 to 3.7. The producer showed about 8.35 cycles/input of FP register pressure in that build. The events can overlap. They are diagnostics for that earlier build.
* a7 and a9 introduced nine-byte keys first in the scan and then in the producer. The first dual selector in a6 failed the reference check. An alignment fault in a8 required aligning the new constant table. Both were corrected before measuring. Only passing runs supplied timing comparisons.
* a10 halved scratch again. The extra input sweeps overwhelmed the scan improvement. a13–a14 changed key lookahead, rotation chains and scratch padding. a17 tried a 12-byte representation after correcting an early-load offset. a18 varied the first diagonal schedule and fixed H coefficients. a19 retested 1/2/4/8-region interleaving. A two-region tile gave about 3.1 ms in the scan, but cost over 5 ms to produce. Eight stayed best overall.
* In a15 the isolated producer tail still took about 8.5 cycles/input with hot keys and a small store destination, versus 10.0 with full key and store streams. This replay uses synthetic input and does not predict an end-to-end saving.

Next I would reconsider the cost of the fixed FFT and variable product together. The producer tail is the largest isolated arithmetic cost. A useful experiment would combine the last two FFT levels and scalar multiplication in a different circuit, retaining equality with the original reference. Another small change in prefetch distance looks low priority.

## Reproduction

In a private Peach working directory copy this folder's Python, C++, header and shell files, plus guard.sh, field.h, kernels.h, main.cpp and oracle.h from the parent folder. Use the parent storage guard and run one benchmark at a time. The third argument enables full-size dense checks on all three seeds.

~~~sh
bash final.sh c3 25 dense
python3 -B validate.py c3/log 25
~~~

Rebuild the 37% control separately as in the parent report. The [off-host record](C:/Users/peter/.codex/artifacts/permute_conv/push45-peach-J7n569gC/run.tar.gz) includes intermediate sources in a1–a19, generator, assembly, logs, host data and manifests. Failed builds and checks are retained as development history. Regenerate binaries from source. The 37% source and inherited assembly are pinned by the parent artifact references. From this folder run [verify.py](C:/Users/peter/.codex/artifacts/permute_conv/push45-peach-J7n569gC/verify.py) using Python -B. The archive SHA256 is 549aa30e42a9d58233883ae8a3ec0303a510f1589fd8b5dbd04edda5039ad749. All 193 entries, 16 inherited inputs and 99 source files checked off-host, and generation reproduced the assembly before temporary files were removed.
