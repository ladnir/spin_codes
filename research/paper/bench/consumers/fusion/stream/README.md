# Forward leaf generation with a reverse SPIN transpose

The [TCP follow-up](network/README.md) measures buffered sends and independently varies compute tile size, correction message size and propagation delay.

**The paired test needs no per-block permutation or index negotiation.** On Peach, 2²⁰ stationary random OTs took 9.270 ms with the original schedule, 8.885 ms with fused generation and one correction message, and 7.862 ms with 13 correction messages. These are local socket completion times. The pipelined version changes the framing of the protocol. This experiment leaves the shipping libraries alone.

## Which index matters?

A stationary tree produces leaves in increasing order. For tree number `t`, leaf `j` and tree size `L`, the stream position is `p = t*L + j`. The reverse kernel consumes 64-block epochs in descending order. It preserves order inside each epoch. With a padded input length of `N` blocks, the equivalent encoder input position is

```cpp
auto i = N - 64 - (p / 64) * 64 + p % 64;
```

This maps the first group to the last group, leaving the 64 lanes in place. Padding belongs at the end of the producer stream and travels through the same mapping. The assembly change advances the input pointer by 1,024 bytes while the coefficient and route pointers still run backward. No actual permutation pass is needed.

In the packed receiver we can avoid even the sparse index conversion. While a tree is resident, the receiver XORs its leaf sum, sender correction and base VOLE share into the tree-local puncture and sets its low bit to the corresponding base choice. The corrected block and choice bit then travel together. The sender still labels its corrections by original tree number. An independent consumer of the sparse coordinates could use the formula above.

[Stream.h](Stream.h) implements the template boundary. The producer supplies contiguous blocks, the sink consumes complete epochs and the producer keeps up to 63 extra blocks for the next tile. The sink divides a tile at scratch policy boundaries, preserving six SIMD carry vectors. With 24 trees of 6,720 leaves the working tile is about 2.46 MiB. The test reuses an existing full-size allocation. It makes no peak-memory claim.

## How timing changes

The original receiver refreshes its cached leaves while the sender prepares corrections. In the single-message experiment the receiver needs those corrections before it can finish its first tile. At 2²⁰ the sender took 3.267 ms to reach the first send. [Pipeline.h](Pipeline.h) and the [protocol adapter](pipeline.py) let the sender deliver one batch of corrections after each 24 trees. That moved the first send to 1.023 ms. There are 312 trees, so the same 4,992 bytes of correction payload travel in 13 messages of 384 bytes each, before framing. This setup uses awaited sends. It can incur substantial additional costs over a network.

| Requests | Existing, ms | Fused, one message, ms | Fused, 24 corrections per message, ms | Reduction from existing |
| ---: | ---: | ---: | ---: | ---: |
| 524,288 | 3.865 | 3.977 | 3.270 | 15.4% |
| 1,048,576 | 9.270 | 8.885 | 7.862 | 15.2% |
| 1,048,704 | 9.765 | 8.837 | 7.882 | 19.3% |
| 2,097,152 | 21.627 | 20.337 | 18.531 | 14.3% |

The [paired harness](wall.inc) used one local async socket pair. Two single-threaded executors on CPUs 15 and 7 ran the parties of one OT batch together. Elapsed time covers dispatch through completion of both final hashes. Initial cache construction, provision of fresh base correlations and full result checks were outside the timer. Each case ran five warmups and 61 measured batches per process, rotating order across three processes. All 2,196 measured batches passed. At 2²⁰ the three pipelined medians were 7.861, 7.862 and 7.864 ms. Results use the median of process medians. Peach is a Ryzen 9 7950X at 4.5 GHz with boost off. We used GCC 15.2 and generated AVX-512 assembly.

We separately timed the parties **sequentially** with buffered transport, matching the [previous measurement](../../NATIVE.md). At 2²⁰ the sum fell from 10.956 to 10.411 ms on separate CCDs with automatic stores and 24-tree tiles. On one core with streaming stores, 16-tree tiles reduced it from 11.947 to 11.022 ms. Those runs used one message. The old phase labels in the raw probe include different work after fusion. In particular, the transpose timer in a fused run covers only the outer pass. Compare total times across designs. The [measurement receipt](../../../../data/turbo_epoch_stream_20261221.json) records the per-process results.

## Checks and limitations

The reference explicitly reverses whole epochs after the original, fully materialized expansion and receiver packing. Across seven sizes, the fused one-message output digests matched this reference for 1, 17, 24 and 32 trees per tile over eight fresh rounds each. The digest covers both sender outputs, the selected receiver outputs and the choice vector. The chunked version also matched with 24 and 77 trees per message at four sizes. This includes the 6,722-leaf case where tile boundaries cut through epochs. Each batch additionally checked every selected OT, the code seed and the expansion counters.

Both peers need to agree on the mapping. The resulting OTs generally differ from the original unpermuted fixed-seed outputs. The pipelined variant also requires agreement on message boundaries. The initial batch uses the existing expansion and layout for both peers. The special path applies only to subsequent stationary, packed, semi-honest random OT batches with debug checks disabled. The experiment does not cover malicious checks, regular noise, separate choice vectors, or remote transport. Its per-process flags select exactly one benchmark pair. A library version should keep settings and reusable aligned state with each session. No SIMD carry buffer is stored directly in a coroutine frame.

## Reproduction

Use an isolated working directory containing the [integrated benchmark](../../NATIVE.md) build. Its parent inputs for this test are the final `spin/` source, patched `low/` build, `resident.S`, `fast`, `lowbuild.log`, `final-links.log` and `locks`. Rebuild the machine-specific dependencies and compile commands when changing hosts. The scripts expect the pinned layout and a fresh `epoch/` child directory containing this folder's files. Run [run.sh](run.sh) inside that child, with no other benchmark running. The scripts check their source anchors and a failed comparison stops the run.

The verified off-host archives contain the base inputs and the experiment's sources, generated assembly, flags, patches as applied, executables, raw logs and SHA-256 manifests. The receipt records both archive hashes. Regenerate synthetic test inputs from the benchmark seeds. The next experiment should vary correction message size independently of tile size under realistic transport latency and compare a bounded queue of sends with the awaited sends used here.
