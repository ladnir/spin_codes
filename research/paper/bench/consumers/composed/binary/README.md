# Binary Beaver triples and OLEs with stationary streaming

The [regular streaming update](regular/README.md) supersedes this baseline. It keeps the API below and also streams regular noise from the first batch. Use its measurements when choosing a noise distribution.

Choose a batch size and noise distribution when constructing a session. The default is regular noise. Use stationary noise when enough batches share the same session to recover the initial setup cost. Both options pack the hashes directly into binary shares.

```cpp
#include "libOTe/Tools/Spin/SpinBinary.h"
using namespace osuCrypto::spin_ot;

// Sender task. Use TripleReceiver with the same settings at the other end.
TripleSender session(1u << 19, osuCrypto::SdNoiseDistribution::Stationary);
for (auto& batch : batches)
    co_await session.expand({batch.a, batch.b, batch.c}, prng, socket);
```

Allocate one session per endpoint outside the batch loop. For n requested triples, each output span holds ceil(n/128) blocks. Ignore padding bits past n. For binary OLE use `OleSender` and `OleReceiver` with `{a, {}, c}`. Keep the three disjoint output spans, session, PRNG and socket alive and exclusive until the call finishes. After an interrupted active batch, discard the partial output and recreate both sessions.

## Automatic selection

Both endpoints must use this version of the adapter, the same number and kind of correlations and the same noise distribution. The [adapter](SpinBinary.h) uses libOTe's base correlation generator on every call. Regular noise uses the standard expansion. Stationary noise initializes a seed cache during the first expansion. Before hashing that batch, each party queues a one-byte layout capability. They read the peer's byte before returning. The exchange costs 18 bytes in total with coproto framing, once per stationary session. Earlier experimental versions lack this exchange.

If both encoders support the [reverse stream](../README.md#using-the-adapter) at the requested geometry, all subsequent batches use it. Otherwise both parties keep using ordinary expansion. This coordination matters because the streamed path changes the input permutation and the correction message boundaries. The current generated AVX-512 path covers padded OT counts from 2¹⁹ through 2²¹. A triple consumes two OTs and a binary OLE consumes one. The application has no scheduling or buffering settings.

Apply [libote_binary.patch](libote_binary.patch) after the [composed patch](../README.md#using-the-adapter) and rebuild. The binary adapter targets the semi-honest SPIN configuration with VAES, BMI2 and AVX-512. The stationary setup uses the heuristic banked family. Functional tests do not establish a security guarantee for that family. This patch leaves the existing triple and volePSI entry points unchanged.

## Peach measurements

At 524,288 triples per batch and 1 ms added RTT, automatic stationary mode took 7.69 ms per repeat. Regular took 8.85 ms and the stationary control with reverse kernels disabled took 10.05 ms. Over 65 batches the automatic stationary session took 624.9 ms versus 674.7 ms regular. The 10 ms RTT sweep favored regular even after 161 batches.

| Correlations per batch | Added RTT (ms) | First regular | First stationary | Repeat regular | Repeat stationary | Stationary ahead from batch |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 262,144 triples | 1 | 79.45 | 90.89 | 5.22 | 4.79 | 29 in the main sweep, 36 in the longer sweep |
| 524,288 triples | 0 | 103.70 | 126.58 | 6.96 | 6.02 | 27 |
| 524,288 triples | 1 | 106.67 | 129.48 | 8.85 | 7.69 | 22 |
| 524,288 triples | 10 | 129.32 | 156.10 | 26.12 | 25.99 | No crossover through 161 |
| 1,048,576 triples | 1 | 157.63 | 203.04 | 17.42 | 14.66 | 18 |
| 1,048,576 OLEs | 1 | 105.14 | 129.10 | 8.85 | 7.70 | 22 |

At 524,288 triples, coproto counted 89,833 bytes for the initial regular batch and 183,867 for the initial stationary batch across both directions. Repeat traffic fell from 77,301 bytes regular to 8,541 stationary. Regular requested 1,792 new extended base OTs per repeat. Stationary provisioned 312 new base VOLEs per repeat.

The first batch includes construction, initial base OT setup and the stationary capability exchange where applicable. Repeats include fresh base correlations. Each number is elapsed time for the pair in milliseconds. The first and repeat columns give medians across six processes. For repeats we take the median within each process first. Each process keeps its sessions alive.

To measure when stationary recovers the startup cost, we sum times for each prefix of batches in every process. We take the median across processes at each prefix. The crossover is the first batch from which the stationary median total remains lower through the end of that sweep. Longer sessions of 97 and 161 batches with four processes per mode cover the smallest and highest-latency cases respectively. Treat these crossover counts as workload-specific estimates.

## Verification and reproduction

[BinaryBench.cpp](BinaryBench.cpp) checks every reconstructed output block and compares the packing code with the original `SilentOtTriple` compressors. It checks base correlation counts after every batch. [Fallback.cpp](Fallback.cpp) is linked only into a separate control executable. It simulates missing reverse kernels on both endpoints or on just one pinned worker. The mixed checks also cover sizes below and above the generated kernel range. [report.py](report.py) checks frame sizes to confirm both parties fell back together. The tests used 104 audit batches and 6,564 measured batches.

The benchmark uses a Ryzen 9 7950X at 4.5 GHz with boost off, GCC 15.2 and the C++ SPIN generator. Sender and receiver run on CPUs 15 and 7. A TCP relay on CPU 4 delays traffic over loopback by half the configured RTT per direction. ACKs stay local. The relay does not model loss or bandwidth limits. Timing excludes establishing transport, creating executors, allocating caller outputs and verifying results.

In a fresh directory beside the completed `finalcomposed/` build with its uninstrumented `check-src/` overlay and the campaign's `locks` file in the parent, run these commands serially.

```sh
python3 build.py
bash measure.sh
bash extend.sh
python3 report.py . results.json
```

[build.py](build.py) uses the compile and link commands in `finalcomposed/checks.log`. Rebuild the prerequisites and regenerate machine-specific commands when changing hosts. [measure.sh](measure.sh) rotates through all six orders of regular, stationary with fallback forced in the control, and automatic stationary. [extend.sh](extend.sh) alternates regular and automatic stationary. The [current measurements](../../../../data/turbo_ot_binary_auto_20261221.json) include process samples and checksums. The [earlier measurements](../../../../data/turbo_ot_binary_20261221.json) used explicit scheduling.

The verified off-host archive includes the source overlay, scripts, link inputs, original compressors, executables, machine details, raw logs and dependency checksums. Recreate synthetic inputs from the harness seeds.
