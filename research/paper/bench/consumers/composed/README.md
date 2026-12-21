# Composing stationary random OT

The [regular and stationary binary sessions](binary/regular/README.md) pack shares directly. Their comparison includes fresh base correlations and first-batch setup.

A stationary PPRF producer generates one tile, applies the per-tree corrections and hands the tile to a [SPIN reverse stream](../../../../../spin/README.md#feeding-a-transpose-in-tiles). After the last input, SPIN evaluates output tiles in increasing order. A templated consumer hashes each tile directly into the caller's sender pairs or receiver blocks and choice bits. The producer and the two consumers share one [driver](SpinRandomOt.h). The driver owns the suspension points. SIMD work runs in synchronous helpers.

## Using the adapter

This experiment requires the **same opt-in layout at both endpoints**. It supports packed, semi-honest, non-debug random OT with a warm stationary seed cache, banked SPIN and exact aligned requests in [2¹⁹, 2²¹]. The tested build uses VAES, BMI2 and both generated AVX-512 stages. The banked setup is heuristic. The measurements and output checks give no new distance or security guarantee.

Build the current SPIN sources. In the pinned consumer checkout, follow the [integrated patch sequence](../NATIVE.md) through [banked](../libote_banked.patch), omitting the benchmark probes. Then apply [libote_composed.patch](libote_composed.patch) with `git apply` at the libOTe root and rebuild. The patch includes the driver header. The existing in-place and correlated interfaces continue to produce full results.

Configure both sides with stationary SPIN, perform the ordinary initial expansion and supply fresh matched base correlations via `setBaseCors` before each subsequent batch. Each endpoint calls its own operation, with the two peers running concurrently.

```cpp
#include "libOTe/Tools/Spin/SpinRandomOt.h"

// Sender, with K writable pairs and the delta used to supply base correlations.
co_await osuCrypto::spin_ot::sendRandom(sender, pairs, delta, senderSocket,
    {.treesPerTile=16, .correctionsPerMessage=24, .outputBlocks=16384});

// Receiver, in the other task, with K writable blocks.
co_await osuCrypto::spin_ot::receiveRandom(receiver, choices, blocks, receiverSocket,
    {.treesPerTile=13, .correctionsPerMessage=24, .outputBlocks=3968});
```

Keep each peer, socket and output buffer alive and exclusive until completion. Use separate buffers for protocol scratch and outputs. The receiver resizes the choice vector. Scheduling is passed by value. Both peers must agree on the batch geometry and corrections per message. Compute tiles and output tiles are local decisions. Output sizes must be positive multiples of 128 blocks. There is no negotiation or automatic fallback.

**Ordering.** For tree `t`, width `L` and tree-local position `j`, the producer writes position `p=t*L+j`. It appends zeros through position `2*K-1`. That stream position corresponds to natural transpose index `2*K-64-64*(p/64)+p%64` with integer division. Corrections therefore use the tree-local punctures before the handoff. A fixed seed can give different outputs from an ordinary natural-order call. The digest reference explicitly applies this permutation.

**Transport and lifetime.** Earlier frames share immutable slices of a single batch allocation through coproto's buffered sends. The last frame uses an awaited reference send to observe transport errors. In the closed-socket test, buffering all frames and awaiting only `flush()` allowed the sender to return success. The final version retains a flush after hashing. Completion is local and gives no peer acknowledgement. A failed active batch clears the peer. Discard partial outputs and reinitialize both sides before retrying. The [lifecycle test](checks.py) also checks that invalid schedules and a wrong delta leave a fresh batch available, then exercises unequal compute and output sizes on a local socket pair.

## Peach results

At 2²⁰ OTs and 1 ms added RTT the C++ adapter took 6.19 ms. That is 19.4% less wall time than the buffered control and 6.3% less than the tiled prototype. At 40 ms added RTT the four medians span just 0.20 ms. The small rank changes at that delay give little reason to prefer either generator.

| OTs | Added RTT (ms) | Buffered | Tiled prototype | Composed assembly | Composed C++ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 524,288 | 1 | 3.649 | 3.413 | 3.257 | 3.269 |
| 1,048,576 | 0 | 7.536 | 6.221 | 6.149 | 6.122 |
| 1,048,576 | 1 | 7.678 | 6.602 | 6.365 | 6.189 |
| 1,048,576 | 10 | 10.704 | 10.655 | 10.482 | 10.436 |
| 1,048,576 | 40 | 26.280 | 26.145 | 26.083 | 26.171 |
| 1,048,704 | 1 | 7.673 | 6.676 | 6.252 | 6.144 |
| 2,097,152 | 1 | 17.131 | 13.470 | 12.933 | 12.961 |

Times are paired wall milliseconds, reported as the median of four process medians. The [buffered control](../fusion/stream/network/README.md) materializes the transpose output for hashing. The [tiled prototype](../fusion/stream/network/ahead/README.md) splices the kernels into the benchmark and defers the outer stage to the hash call. The composed paths use the public streaming interface and the same adapter. The earlier controls use fully buffered sends. The measurements compare these complete paths. They do not isolate the cost of the final awaited send.

A Ryzen 9 7950X ran at 4.5 GHz with boost disabled and GCC 15.2. CPUs 15 and 7 ran the peers. A TCP relay on CPU 4 delayed traffic by half the added RTT in each direction over loopback. ACKs remained local. Bandwidth limits and loss were not simulated. The timer includes dispatch, correction traffic, refresh, both hashes and sender flush. Initial seed-cache construction, base correlations and verification are excluded. The benchmark reserves full-size storage before timing. Tile reuse reduces intermediate traffic without establishing a reduction in peak allocation.

Each of four passes rotated case order. Each process discarded five warmups and timed 31 batches at 2²⁰ or 21 elsewhere. Each party computed 16 trees per tile and sent or received 24 corrections per full message. Output tiles were 16,384 blocks, increased to 65,536 at 2²¹. Every one of 2,992 measured batches checked all selected messages, code seed advancement, expansion counters and seed-cache reuse. A separate sweep matched 336 fixed-seed digests against the explicit permutation reference across seven sizes, three schedules and both generators.

## Reproduction

Use a fresh directory beside the completed integrated `low/`, `old/full/`, `delivery/`, `epoch/`, `network/` and `leadtest/` trees. Copy this directory and the current repository's `spin/` source tree into it. The parent must contain the pinned build logs (`lowbuild.log` and `final-links.log`) and the campaign `locks` file. Regenerate machine-specific build directories and logs on a new host.

Run [run.sh](run.sh) with Bash on an idle host. [stage.py](stage.py) rebuilds the patch and the paired frontend from the pinned inputs. [checks.py](checks.py) compiles the endpoint sources without timing probes. [measure.sh](measure.sh) runs one process at a time. [report.py](report.py) checks the outputs and summarizes logs. The [data file](../../../data/turbo_ot_composed_20261221.json) records per-process medians and archive checksums.

The off-host archives preserve the source snapshots, generated code, patch, build configuration, executables, scripts, original failure, regression test, host details, raw samples and digest references. Regenerate synthetic inputs from the harness seeds.
