# One coset at a time on Peach

The smaller buffer helped once the passes were separated. The full schedule was faster overall. At K = 2^20 the fastest half-scratch configuration on the confirmation run took 4.161 ms versus 3.653 ms with the original full schedule. The 3 ms target remains open.

## Isolating scratch reuse

Each coset uses every input. The full assembly schedule processes both cosets of each 32-group input tile before proceeding. Separating producers changes when the second transformation reads those same cache lines. To measure this independently of scratch capacity, the first five configurations all stream scratch stores, keep the same row padding and use streaming final output. These are medians of pass medians in ms. The fresh column is a complete sweep of 32 planes. All tests here use the same linear prefix, mixer and grouped prefetch scan from the [assembly study](../README.md).

| ID | Change from preceding row | Seed 113 standalone | Seed 271 standalone | Seed 271 fresh |
|---|---|---:|---:|---:|
| 0 | Original tile order and one scan | 3.673 | 3.653 | 119.78 |
| 1 | Split the scan into two calls | 3.669 | 3.672 | 120.06 |
| 2 | Produce the cosets in separate passes before scanning | 3.913 | 3.926 | 158.94 |
| 3 | Scan each coset immediately, retaining two separate buffers | 4.239 | 4.265 | 150.75 |
| 4 | Reuse the first buffer for the second coset | 4.174 | 4.161 | 149.34 |

IDs 3 and 4 call the same compiled function and vary only the second destination pointer. Reuse saved 0.103 ms standalone and 1.41 ms per fresh sweep on seed 271. The cost of changing the producer order outweighs both gains. The order of consumption has opposite effects in the two workloads. ID 1 includes the state transfer, an extra fence and one changed prefetch boundary. ID 2 adds the separate producer calls and outer fence along with the second pass. These comparisons measure the schedule changes as implemented.

For IDs 0 and 4, separate phase measurements at seed 271 gave 7.97 and 9.87 outer cycles per input, and 7.59 and 8.00 inner cycles per input. The main loss is in the outer. The result is consistent with lost input locality. The counters do not establish that every second input load went to DRAM. Total retired instructions per input stayed near 21.41. Traversing the second pass in reverse groups of 4, 16 or 64, and six input prefetch policies, all lost to the plain ascending half-buffer schedule on seed 113.

## Layout and stores

IDs 5 through 9 repeat IDs 0 through 4 with cached scratch stores. The interleaved cached control uses four-group tiles from the earlier assembly study. At K = 2^20 on seed 271 cached reuse reduced 5.996 ms to 5.135 ms. Streaming still won. On smaller fresh planes the cached, interleaved full schedule was fastest among the four tested configurations.

| K | Planes | Streaming full / reused (0 / 4) | Cached full / reused (5 / 9) |
|---|---:|---:|---:|
| 2^17 | 256 | 124.04 / 127.16 | 100.60 / 105.55 |
| 2^18 | 128 | 116.81 / 123.47 | 101.29 / 106.17 |
| 2^19 | 64 | 127.43 / 143.59 | 118.31 / 139.80 |

The padded scratch uses 128 or 256 rows of K/128 + 4 records each. A half at K = 2^20 occupies 16 MiB plus 8 KiB. Variants a/b (streaming) and c/d (cached) repeat separate/reused immediate consumption at exact power-of-two stride. The exact 16 MiB streaming version took 6.752 ms on seed 271. Removing padding changes the stride as well as the footprint. Keep the padding.

In the main comparison the harness fixes the allocation and changes only the touched range. Each dense check places guard pages on both sides of the requested extent. A separate build requesting only half scratch from BenchPayload took 4.192 ms padded and 6.712 ms tight on seed 113. The underlying allocator rounds large requests to 2 MiB boundaries. These sizes describe the intermediate, excluding the unchanged local prefix tile, state, plan, inputs and outputs.

## Validation and reproduction

All 112 dense comparisons passed. The scan saves and restores all four ZMM state vectors across the midpoint, advances the original doubled route by K entries and the refresh by K/64 entries, and writes the second output starting at K. The linear prefix, mixer, cached mixer, original scan and table initializer matched the prior archive byte for byte. No production dispatch or map changed.

The host was Peach, Ryzen 9 7950X, CPU 2, boost disabled, 4.5 GHz limit, GCC 15.2. The standalone producer runs outside the timer. A fresh sweep uses 512 MiB of disjoint inputs and 1 GiB of retained outputs with scratch reused between planes. Timings cover encoding only. After three warmups, the large standalone confirmation used six reordered passes of 49 samples and the large fresh test used four passes of five sweeps. Each input file specifies log2 K, seed, fresh flag, repetitions, passes, counter group and variant order. Group 2 uses uninterrupted timings. Groups 4 and 6 include phase counter reads and are diagnostic only.

Run `bash research/workstreams/char2_field_spin/transfer37/roof/coset/repeat.sh` from the git root on a quiet matching Linux host with raw counter access and GCC 15. The component scripts were run serially on Peach. The wrapper collects those commands. Rebuild binaries and base.inc using the pinned revision. Preserve results off-host and verify hashes before clearing scratch.
