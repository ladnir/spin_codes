# OT-generation micro-kernels

Isolated kernels for the silent-OT sender at libOTe's SPIN configuration,
K = 2^18 OTs: 128 GGM trees x 4096 leaves (N = 2^19 noise blocks), the SPIN
transpose 2K -> K, and the correlation-robust hash (2 AES per OT). They show
what each stage can reach on its own, and whether SPIN can hide AES work,
before any of it moves into libOTe.

- `kernels.h`: VAES GGM expansion and hash. Formulas match libOTe
  (`RegularPprf.h`, `SilentOtExtSender.cpp`). Variants change batching and
  traversal only; the output stays identical, except the leaf variant marked
  UNPROVEN.
- `bench.cpp`: validates every variant against scalar references (plus the
  FIPS-197 vector), then times each one against its AES-unit floor. It also
  times the SPIN library transpose.
- `fused.cpp`, `otgen_hook.h`, `patch_spin.cmake`: builds patched copies of
  SPIN's AVX-512 route-epoch and outer-group loops. Each copy has a hook that
  runs chunks of real GGM or hash work, compiled either inlined or out of line.
  The SPIN library sources are only read. The copies live in the build tree,
  and the build fails if a patch anchor no longer matches exactly once.
- `run_peach.sh`: builds both binaries and runs them one at a time, pinned to
  one core, under the shared benchmark locks, and only on an idle host.

## Results (Peach, Ryzen 9 7950X, core 15, 4.48 GHz, 2026-11-20)

AES-unit floor: 2 VAES ymm per cycle, i.e. 4 block-rounds per cycle, which is
0.558 ns per AES-128 block. A pure register loop reaches it.

| Stage | libOTe today | Best kernel | Floor | Kernel vs floor |
|---|---:|---:|---:|---:|
| GGM expansion, libOTe PRG | 0.774 ms | 0.521 ms (W=8, breadth-first) | 0.454 ms | 87% |
| GGM, AES+round leaves (UNPROVEN) | — | 0.393 ms | 0.322 ms | 82% |
| SPIN transpose | 0.457 ms | 0.49 ms (library) | — | — |
| Hash | 0.415 ms | 0.299 ms (direct, 8 OTs per iteration) | 0.293 ms | 98% |

The libOTe column is from the earlier in-pipeline profile; the kernels are
measured in isolation with warm caches.

- **GGM:** the libOTe structure (8 trees, breadth-first) is already right.
  Wider batches (16 or 32 trees) and L1-blocked traversal do not help: the
  stage is AES-bound, not memory-bound. Blocked traversal at W >= 16 is slower.
  The 0.25 ms gap to libOTe is implementation overhead around the same AES
  work.
- **Hash:** the gain comes from building each (r, r^Delta) pair with
  `vbroadcasti128` plus xor/and, and storing the ymm straight to the output.
  libOTe instead packs through a stack batch and copies it out. B=16 is slower
  than B=8; streaming stores make no difference here.
- **Leaf PRG (parked):** using the internal-level derivation at the leaves
  saves 0.13 ms. Unlike internal nodes, leaves are output: an adversary may
  see both children of the punctured leaf's parent, one masked by Delta, and
  the children are algebraically tied (`child0 = R(child1 - x) ^ x`). Whether
  that lets Delta be recovered is open. Kept only as a speed bound.

### Overlap of SPIN with AES work (one thread)

`hidden = T_spin + T_work - T_fused`, where all three run in the same binary.

| Work injected into SPIN's loops | hidden |
|---|---|
| GGM, real buffers (8 MiB output) | -0.05 to -0.53 ms (fusion slower) |
| Hash, real buffers (4 MiB in, 8 MiB out) | -0.04 to -0.49 ms (fusion slower) |
| Same hash work on an L1-resident 512-OT buffer | -0.002 to +0.014 ms (0-3% of SPIN) |

The out-of-line hook build gives the same numbers, so the penalty is not
register pressure in SPIN's loop. It goes away when the injected work's memory
footprint goes away, so it is cache interference. With memory out of the
picture there is still no meaningful overlap: SPIN keeps the same two vector
units (GFNI, byte shuffles) as busy as AES does. A port microbenchmark
confirms it: vaesenc, gf2p8affineqb and vpshufb mixes add up, they do not
overlap. Peach runs one thread per core, so SMT co-scheduling was not
available to test.

### Ported into libOTe (2026-11-20)

The direct hash and the GGM loop structure (YMM internal levels with register
sums; leaf level with both keys interleaved) are now in libOTe
(`SilentOtExtSender.cpp`, `RegularPprf.h`, sender and receiver). Fixed-seed
output digests are identical to the old code at logN 13, 18 and 20, with
regular and stationary noise; the Pprf, SilentOt and Spin tests pass.
`frontend_libOTe -spinOtBench -logN 18 -regular -trials 101`, sender, Peach
core 15, medians from two alternating runs each:

| | expansion | compress | hash | total |
|---|---:|---:|---:|---:|
| old, streaming stores (`-nt`) | 0.774 | 0.464 | 0.411 | 1.651 ms |
| new, streaming stores (`-nt`) | 0.560 | 0.470 | 0.343 | 1.373 ms |
| old, cached stores | 0.780 | 0.549 | 0.820 | 2.152 ms |
| new, cached stores | 0.565 | 0.572 | 0.346 | 1.483 ms |

### Closing the GGM gap: 512-bit VAES (`ggm_floor.cpp`)

Split by level, with ablations, 16 groups (Peach, core 15):

| Variant | internal levels | leaf level |
|---|---:|---:|
| floor (AES units) | 0.161 | 0.293 |
| YMM, 1 parent/iter (libOTe port) | 0.191 (84%) | 0.358 (82%) |
| YMM, 2 parents/iter | 0.184 (87%) | 0.315 (93%) |
| ZMM, 2 parents/iter | 0.170 (95%) | 0.303 (97%) |

Four independent YMM AES chains reach only half the AES rate (latency 4,
2 per cycle); eight fill it. ZMM halves the instruction count for the same
AES work and leaves the scheduler room for the stores, sums and feed-forward.
Ported into libOTe under `ENABLE_AVX512` (same output digests, tests pass):
expansion 0.560 -> 0.502 ms, sender total 1.365 -> 1.307 ms (`-nt`).

### Do the data passes cost? (`spin_scale.cpp`)

SPIN library transpose, ns per input block (Peach, core 15):

| logK | 12 | 14 | 15 | 16 | 18 | 19 | 20 |
|---|---:|---:|---:|---:|---:|---:|---:|
| buffer | 128 KiB | 512 KiB | 1 MiB | 2 MiB | 8 MiB | 16 MiB | 32 MiB |
| ns/block | 0.839 | 0.868 | 0.870 | 0.875 | 0.885 | 1.186 | 1.421 |

At K=2^18 SPIN is compute-bound: memory adds about 5% (0.025 ms) over the
L2-resident rate. The GGM kernels hit 95-97% of the AES floor while writing
their full output, and the pipeline hash is 0.045 ms over its isolated time.
So fusing passes is worth at most about 0.07 ms on one core at 2^18. Past
the L3 (2^19 and up, or with all cores of a CCD sharing it) the passes cost
up to 60% of SPIN's time, and that is where fusion pays.

### Hash fusion prototype (`fusehash.cpp`, `otgen_post_hook.h`)

A patched copy of SPIN's outer stage hashes each group's 128 outputs into OT
messages while they are in L1. Mode 1 still writes the K-block output; mode 2
writes each group into an L1 scratch, so the K-block output is never written.
All variants give the reference messages. K=2^18, Peach core 15:

| | ms |
|---|---:|
| SPIN alone | 0.476 |
| hash alone (input hot in L3) | 0.309 |
| separate: SPIN, then hash | 0.801 |
| fused, mode 1 (4 groups per hash) | 0.793 |
| fused, mode 2 (4 groups per hash) | 0.780 |

Fusion saves 0.008 ms (mode 1) to 0.021 ms (mode 2), 1-3%. The fused hash
still costs about 0.30 ms: it is AES-bound plus the 8 MiB message write, not
input-bound. Mode 2 would need a SPIN API that hands each output group to a
consumer instead of writing it. On one core at 2^18 that is not worth it;
the case for it is multi-core or K past the L3.

### Bit-vector SPIN transpose (`bitenc.h`, `bitenc_bench.cpp`)

One bit per position instead of 128-bit records: the map libOTe's
correlated-OT receiver applies to its choice bits (today by widening each
choice byte to a block and running a second full record transpose). Bit
exact against lane 0 of the record transpose (scalar oracle at K=2^14 and
2^18, fast kernel at 2^18, dense and regular-noise inputs). K=2^18, Peach:

| Phase | v1 | best |
|---|---:|---:|
| inner (22-bit state, 8192 epochs) | 0.077 (tables, serial XOR) | 0.037 (GFNI 8x8 blocks, `inner3`) |
| route (131k nibble gathers) | 0.080 | 0.064 (scalar on byte offsets, `route3`) |
| symbols (GF(2^32) tower, 9 GFNI muls) | 0.003 | 0.003 |
| RS map (fixed 256 -> 128 bits) | 0.024 | 0.023 |
| **total** | 0.187 | **0.129** |
| 128-bit record transpose | 0.48 | |

The bit transpose is 3.8x faster than the record pass it would replace.
The route is bound by its scattered reads: a byte-record route of the same
packets costs 0.066-0.069 ms, so a byte encoder would not route faster,
and its inner and outer would carry 8x the data. Region-major routing
(L1-resident reads, scattered byte writes) was slower (0.102 ms).

### What this means for one core

With no overlap, the single-core limit is the sum of the stage floors:
0.454 + 0.293 + SPIN (0.49) = 1.24 ms. The best kernels together give
0.521 + 0.49 + 0.299 = 1.31 ms, about 95% of that limit; today's libOTe
(1.648 ms) is about 75%. Beyond that, only fewer AES calls (the leaf PRG),
a faster SPIN, or more cores help.
