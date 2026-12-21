# Stationary OT with independent compute and message sizes

The [follow-up on receiver scheduling and hashing](ahead/README.md) tests the same buffered protocol with earlier generation and a tiled handoff from SPIN to the final OT hash.

**Buffering freed the sender earlier in all 25 matched comparisons with 24 corrections per message.** At 1 ms added round-trip time the sender finished 0.756 ms earlier, while the pair finished just 0.004 ms earlier. Most of the wall-time improvement over the original protocol comes from the fused, pipelined schedule.

## Results on Peach

All results are for 2²⁰ stationary, packed, semi-honest random OTs after seed-cache construction. Each fused run used 16 trees per compute tile. The numbers 24 and 48 below refer to corrections per message. Times are milliseconds from starting both parties to completion of both hashes and the sender flush.

| Measured RTT | Original | Await 24 | Buffer 24 | Await 48 | Buffer 48 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.045 | 9.401 | 7.884 | 7.484 | 7.579 | 7.489 |
| 1.055 | 9.624 | 7.897 | 7.893 | 7.807 | 7.838 |
| 10.225 | 11.724 | 10.727 | 10.619 | 10.707 | 10.893 |
| 40.490 | 28.097 | 26.332 | 26.285 | 26.291 | 26.206 |
| 80.489 | 48.191 | 46.291 | 46.280 | 46.328 | 46.335 |

| Added RTT | Sender, await 24 | Sender, buffer 24 | Sender saving | Pair saving from buffering |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 7.739 | 6.864 | 0.875 | 0.400 |
| 1 | 7.121 | 6.365 | 0.756 | 0.004 |
| 10 | 6.266 | 5.610 | 0.656 | 0.108 |
| 40 | 6.575 | 6.168 | 0.407 | 0.047 |
| 80 | 6.585 | 6.188 | 0.397 | 0.011 |

The awaited operation completes on local write completion. The buffered operation transfers ownership to coproto and lets SPIN continue. Neither mode waits for a protocol reply per message. Once the receiver is waiting for a correction, finishing the sender’s final hash sooner may do little for pair completion. At 80 ms added RTT, the buffered 24-correction run recorded the first send at 1.18 ms and first receive at 41.39 ms, each relative to that party’s own expansion start.

The 16/24 buffered setting is a useful starting point. There is no consistent winner between 24 and 48 corrections. The latter uses seven messages including a short final message, compared with thirteen at 24. Both carry 4,992 bytes before framing.

## Implementation

[The previous prototype](../README.md) limited each compute tile to the current message. Here [Tiles.h](Tiles.h) separates generation, sparse correction and commit. The [sender](sender.inc) generates a full tile and releases every complete message before committing the tile to the reverse pass. With 16/24 it generates trees 0–15, then 16–31, then publishes corrections 0–23. The [receiver](receiver.inc) generates a tile before waiting for the messages covering it. It retains unused corrections for the next tile. Both sides preserve up to 63 leftover blocks and six state vectors. The peer agreement covers mapping and framing. Tile size is a local decision.

Buffered frames share an owned allocation covering the current batch. Each correction is written exactly once. The timer includes the final flush after hashing. The harness runs one batch at a time, bounding outstanding correction payload to 4,992 bytes at this geometry. The aligned SIMD state lives in heap-owned storage outside the coroutine frame. This research adapter changes message framing and assumes both peers have opted into the same mapping. It leaves the default libraries unchanged.

## Transport and measurement

[Relay.h](Relay.h) connects two loopback TCP legs with TCP_NODELAY. Each direction forwards bytes in order at deadlines measured from arrival at the relay, adding half the configured RTT. Arrivals can overlap. Five 64-byte echoes per process measure application RTT after a warmup. RTT values in the table aggregate the process medians across modes. The first row has zero artificial delay. Kernel ACKs stay on loopback. This emulates propagation delay only. It does not reproduce a remote congestion window, packet loss, bottleneck bandwidth or WAN jitter. The benchmark transport assumes successful, uncancelled operations and uses an external process timeout.

Peach ran a Ryzen 9 7950X at 4.5 GHz with boost off, GCC 15.2 and Boost 1.83. The sender, receiver and relay used CPUs 15, 7 and 4. Each benchmark ran one pair. Fresh base correlations were supplied outside the timer. Every batch checked all selected OTs and seed and counter progression. Five warmups preceded each measurement. The [receipt](../../../../../data/turbo_tcp_stream_20261221.json) contains the process medians.

- The grid crossed 8, 16 and 24 compute trees with 8, 24, 48 and 96 corrections, both send modes and 1 or 20 ms added RTT. Two passes in opposite orders measured 15 batches per process.
- The confirmation used five passes rotating the five configurations through each order position, with 21 measured batches per process. Tables use medians of process medians. The grid and confirmation verified 4,065 timed batches.
- Separate checks compared 320 complete output digests with the materialized permutation reference at four sizes. They included 17/77 and 16/24 boundaries, both send modes and 6,722-leaf trees.

To reproduce, finish the [paired build](../README.md) in an isolated directory named `epoch`. Copy the contents of this folder to a fresh sibling `network` and run [run.sh](run.sh) there. [build.py](build.py) reuses the prior build commands and replaces only the two OT and frontend translation units. The single-pair CLI uses `-tile` for trees per compute tile, `-chunk` for corrections per message, `-buffered` for queued ownership and `-rtt` for added round-trip microseconds. Omit both size flags for the original control. Regenerate machine-specific build directories and synthetic inputs on a new host. The verified off-host archives retain sources, assembly, configurations, build records, binaries, raw samples and hashes.
