# Peach forward benchmark, 45% RS[4,2]

The [follow-up assembly implementation](push/README.md) reached **7.024 ms** with unchanged outputs. This page records the original intrinsics comparison.

The best initial 45% configuration measured **9.239 ms** against **2.931 ms** for the existing optimized GF256 encoder, 3.15× on the same machine. Both take 16 MiB of input into 32 MiB of output at rate one half. Only the 45% RS[4,2] construction from the [audit](../audit/README.md) was implemented here. The 45% version uses intrinsics and conventional 16-byte prepared scalar tables. The 37% control uses the earlier scheduled assembly.

## Confirmed results

One Peach Ryzen 9 7950X core, CPU 2, 4.5 GHz frequency limit, GCC 15.2 and Clang 21, -O3 -std=c++20 -march=znver4. All benchmarks ran serially under the shared locks. Each 45% timing cell is the median of three seed medians (113, 271, 577). Each median uses 23 calls after six warmups, with configurations rotated. The control uses the same seeds, payload generator and number of repetitions in a separate run. The two builds and control were sequential, so small differences may reflect host conditions.

| Compiler | ID | Scratch writes | Scratch prefetch | Full ms | Producer ms | Routed scan ms |
|---|---:|---|---|---:|---:|---:|
| GCC | 0 | cached | none | 9.313 | 4.967 | 4.283 |
| GCC | 1 | streaming | none | 9.623 | 4.606 | 4.919 |
| GCC | 2 | streaming | 128 ahead | 9.631 | 4.612 | 5.035 |
| GCC | 3 | cached | 128 ahead | **9.239** | 4.939 | 4.269 |
| Clang | 0 | cached | none | 9.831 | 5.029 | 4.713 |
| Clang | 1 | streaming | none | 9.837 | 4.481 | 5.287 |
| Clang | 2 | streaming | 128 ahead | 9.966 | 4.453 | 5.538 |
| Clang | 3 | cached | 128 ahead | 9.839 | 5.003 | 4.793 |

Full times are uninterrupted. The other columns use a separate run with clock reads around each producer stage. Scan time is the remainder and includes timing overhead. Prefetch variants hint one of every four routed records a packet ahead. Output stores are streaming in every variant. The timer includes both cosets, route and store fences. It excludes setup, allocation, payload generation, agreement checks and all commitment work.

| Seed | GCC ID 3 ms | GF256 ms |
|---|---:|---:|
| 113 | 9.21573 | 2.87812 |
| 271 | 9.23888 | 2.93108 |
| 577 | 9.29059 | 2.94582 |

GCC ID 3 lost to ID 0 on seed 577. The observed prefetch difference is minor. Both stages exceed the [optimistic arithmetic estimate](../CIRCUIT.md). This implementation still needs input/output transposes, two input sweeps and FFT workspace traffic. At the nominal clock 9.239 ms is 39.65 cycles/input. Treat that value as a conversion, not a counter reading. The early 4.2–5.2 ms estimates assumed a similar implementation gap to the optimized assembly. The present timing is well above those estimates. Neither the performance floor nor the feasibility of 5.32 ms is established.

## Native checks

[main.cpp](main.cpp) builds a deterministic MT fixture with nonzero scalars and per-region shuffles. It retains the unprepared scalars for verification. [field.h](field.h) uses an AES byte tower with w²+w=0x20 and u²+u=0x2000. The latter constant is a quadratic-field element. The source of each group is two 128-coefficient polynomials in normalized additive bases. For each byte x the first evaluation node is the even root of y²+y=x and the second is its translate by one. Equivalently the first is numerically smaller. The polynomial p₀(y²+y)+y p₁(y²+y) has degree below 256, and all basis terms have distinct leading degrees.

[kernels.h](kernels.h) computes one coset at a time. The 16 MiB scratch buffer holds 256 regions of 4,096 records. Each 64-byte store spans four groups. Eight regions are interleaved in memory. Prepared route indices map the original group g to (g rounded down to four) times eight plus its lane, with the region supplying a separate base offset. The output keeps the original order. The state crosses the coset boundary. A change of FFT basis order to 0,3,1,2,4,5 allows the 64-state interpolation to swap record lanes twice. Its logical nodes remain 0..63 to 64..127.

[oracle.h](oracle.h) independently computes dense basis evaluations, scalar tower arithmetic, route validity, explicit emission and transpose feedback, and direct interpolation. All four lanes at all positions matched at 128, 256 and 4,096 groups. Each compiler checked all three full-size seeds before timing them. A UBSan build passed both smaller sizes. Every timed sweep checked full-buffer equality across variants outside the timer. The tests check functionality. Setup randomness in the proof is ideal and this fixture is deterministic.

## What changed during measurement

The initial GCC cached version took 22.225 ms (pooled median, three seeds, 19 calls each). Linked code showed an unnecessary scalar byte reduction loop in the final butterfly. The next build precomputed those constants, stored keys in producer order and forced the constant-size vector expansions inline. It took 12.033 ms on GCC and 11.658 ms on Clang in shorter runs. A seed-113 comparison then tested 2, 4, 8 and 16 interleaved regions. Eight was selected before the confirmation suite. These are combined implementation changes. The measurements do not isolate the effect of each.

The GCC ID 0 scan has 232 static GFNI instructions and 71 vector stack references in the linked function. The ID 3 counts are 464 and 137 with duplicated code paths. These static counts include function boundaries and do not measure dynamic spills. Inspect live ranges before attempting the next rewrite. I would start with the producer since it takes about 4.94 ms alone. Fuse the last FFT levels with the quadratic butterfly and key expansion in a register-tiled kernel, then measure L1 traffic and the store schedule. The scan also needs explicit register allocation.

## Replay and preserved evidence

Run [confirm.sh](confirm.sh) using bash in a fresh private directory on Peach containing the native sources, guard and [report.py](report.py). It requires the listed compilers, GNU objdump, Python 3 and the AVX-512/GFNI machine. Allow 20 GiB free plus scratch. The guard pins the core and holds all locks. Regenerate binaries and disassembly locally on the test machine. No private witness data is required.

The [raw control](control.cpp) includes the archived GF256 wrapper and calls its direct run function without basis conversions. For [control.sh](control.sh) populate source from Git f0656bf4b8807ee942fb04fe41d064578b642fe6, subtree spin/experiments/char2_field_spin. Copy gf37.cpp from ../../transfer37/pcs. Restore the 16 paths in inherited.sha256 from the existing outer37-peach-J9rXCXLB, cosettiming37-peach-8HDKmnG8 and spacing37-peach-CNo1h212 records. Run the control separately.

The [off-host record](C:/Users/peter/.codex/artifacts/permute_conv/raw45-peach-dBnEsJY4/run.tar.gz) includes the native sources, earlier trials, timing rows, build settings, host logs, summary and manifests. Its SHA256 is d5e389038181b2ec0c2a35ebf2bacfd1aed2485b5bdd7759e059614657cf9bff. From this folder run the [verification script](C:/Users/peter/.codex/artifacts/permute_conv/raw45-peach-dBnEsJY4/verify.py) with python -B. All 42 record entries, 16 inherited inputs and 99 pinned source files passed verification before scratch removal.
