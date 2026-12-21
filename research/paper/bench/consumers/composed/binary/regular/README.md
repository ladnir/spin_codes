# Streaming regular binary triples and OLEs

The [compact tree follow-up](compact/README.md) isolates the jump just above 524,288 triples and tests a patch that removes the separate choice-bit masking pass.

Regular sessions can now stream from the first batch. On Peach at 1 ms added RTT, this reduced repeat time from **8.88 to 7.55 ms** for 524,288 triples and **17.50 to 13.41 ms** for 1,048,576 triples. The choice between regular and stationary still depends on the batch size and the cost of communication.

## Using the adapter

Build the current SPIN sources. Apply the [binary adapter and its prerequisites](../README.md#automatic-selection), then apply [libote_regular.patch](libote_regular.patch) at the libOTe root and rebuild both peers. This patch targets the pinned libOTe sources and the semi-honest binary sessions. It leaves the existing general-purpose Silent OT calls unchanged.

```cpp
#include "libOTe/Tools/Spin/SpinBinary.h"
using namespace osuCrypto::spin_ot;

TripleSender session(1u << 19);  // Regular by default.
for (auto& shares : batches)
    co_await session.expand({shares.a, shares.b, shares.c}, prng, socket);
```

The other party uses `TripleReceiver` with the same number of triples. For stationary sessions pass `osuCrypto::SdNoiseDistribution::Stationary` as the second constructor argument on both sides. For binary OLE use `OleSender` and `OleReceiver` with `{a, {}, c}`. Each nonempty span holds ceil(n/128) blocks. Keep the session, PRNG, socket and disjoint output spans alive and exclusive until completion. Discard partial output and recreate both sessions after an interrupted active batch.

The [session](SpinBinary.h) automatically selects the path. Both peers must use this revision and agree on count, operation and noise. Regular peers now exchange one byte each at the start of the first batch, so earlier regular sessions are wire-incompatible. Each side queues its offer before preparing the fixed Full plan. A negative response on either side selects ordinary expansion on both sides. The exchange adds 18 bytes including framing once per session. Repeat traffic is unchanged. At 524,288 triples it is 77,301 bytes regular and 8,541 bytes stationary across both directions.

## Implementation

The [producer](RegularTiles.h) calls the existing eight-tree sender and physical receiver expansion kernels. Only the destination row wraps modulo eight. The tree number still identifies the root, base OTs, correction message and programmed leaf. The receiver maps each puncture through `physicalLeafIndex`. Complete trees clear the choice lane during leaf stores. Compact trees need an additional masking pass within the tile. Both paths set the low bit at the reconstructed puncture.

Both parties consume physical leaves in tree order, followed by any zero padding. For 2K input records, position p in this stream represents input index `2*K-64-64*(p/64)+p%64` of a conventional transpose, with integer division. This fixed permutation can change the shares produced for a given seed. The [reference check](Reference.h) uses ordinary PPRF expansion and explicitly applies that permutation before the full transpose and the original triple compressors. It compares every sender and receiver share on two fresh batches at each of six sizes for each generated backend.

The [SPIN stream](../../../../../../../spin/README.md#feeding-a-transpose-in-tiles) borrows the regular workspace's existing Full plan and route buffer. It retains six carry vectors and one partial epoch between pushes. The [consumer](SpinBinary.h) packs the hash outputs directly. A regular session reuses its Full plan with fresh base OTs each batch. Stationary keeps its seed cache, banked plan refresh and fresh base VOLEs. The regular path does not require the heuristic banked family. These functional and performance checks give no new security guarantee.

## Peach results

The table reports paired wall time in ms. Each pair of first and repeat timings includes base correlation generation and both parties' work through flush. First batches include both session constructors and layout selection. Repeat times are medians of four process medians, each over the remaining 21 batches. All four cases rotated through each timing position. One triple consumes two OTs. The table counts output correlations.

| Output | Added RTT (ms) | First regular before → now | Repeat regular before → now | Repeat regular assembly | Repeat stationary |
| --- | ---: | ---: | ---: | ---: | ---: |
| 262,144 triples | 1 | 79.16 → 78.67 | 5.24 → 4.93 | 4.93 | 4.84 |
| 393,216 triples | 1 | 94.90 → 91.70 | 9.01 → 7.20 | 7.20 | 6.24 |
| 524,288 triples | 0 | 103.58 → 100.09 | 7.02 → 5.78 | 5.77 | 6.02 |
| 524,288 triples | 1 | 105.98 → 102.67 | 8.88 → 7.55 | 7.46 | 7.72 |
| 524,288 triples | 10 | 128.94 → 129.47 | 26.12 → 25.78 | 25.77 | 26.00 |
| 524,416 triples | 1 | 109.96 → 104.87 | 13.14 → 10.19 | 10.16 | 7.65 |
| 655,360 triples | 1 | 124.31 → 118.34 | 15.86 → 11.31 | 11.10 | 9.68 |
| 1,048,576 triples | 1 | 158.94 → 151.38 | 17.50 → 13.41 | 13.31 | 14.45 |
| 1,048,576 OLEs | 1 | 105.88 → 102.04 | 8.85 → 7.48 | 7.50 | 7.67 |

The before and after columns and stationary column use generated C++. At 10 ms added RTT, the regular first batch was 0.53 ms slower. Repeat batches still improved slightly. Moving from 524,288 to 524,416 triples changes the regular tree width from 16,384 to 16,388. The compact tree path remains substantially slower. This sweep does not separate the cost of padding, compact leaf generation and the extra masking pass.

## Reproduction

Peach uses a Ryzen 9 7950X at 4.5 GHz with boost disabled and GCC 15.2. The two parties ran on CPUs 15 and 7, with a TCP relay on CPU 4. Delay was split across both directions on loopback. ACKs stayed local. The relay did not model bandwidth limits or loss. Transport setup, executor creation, caller output allocation and share verification were outside the timer.

Use a fresh directory alongside the previous `finalcomposed/` and `binaryauto/` builds, with the campaign's `locks` file in the parent. Copy the current `spin/` source tree and this folder's files into that directory. Rebuild the pinned prerequisites and regenerate machine-specific paths when moving hosts. Run the following serially.

```sh
bash spinbuild.sh
python3 build.py
bash measure.sh
python3 report.py . results.json
```

[build.py](build.py) derives the patch and rebuilt endpoints from the pinned inputs. [measure.sh](measure.sh) runs both generated backends, compares the previous regular implementation with the new paths and checks every reconstructed output. It also runs the [mixed capability control](Mixed.cpp) with a simulated missing reverse kernel on each pinned worker separately. Both parties fall back when one worker lacks support. The off-range checks cover padded OT counts of 262,144 and 2,097,408. The binary adapter itself still requires the VAES, BMI2 and AVX-512 build.

[Recorded results](../../../../../data/turbo_ot_regular_stream_20261221.json) include 3,168 measured batches and checksums. An additional 96 audit batches cover mixed capabilities, padding and out-of-range sizes. The verified off-host archive includes the setup and generator sources, patches, compiled binaries, inputs, scripts, logs and prerequisite hashes. Recreate synthetic inputs from the test seeds.
