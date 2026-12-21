# Feeding the final OT hash from cache

At 2²⁰ OTs and 1 ms added round-trip time, hashing the outer encoder's output in 256 KiB pieces reduced paired completion time from **7.863 to 6.569 ms** on Peach. The largest gain was at 2²¹, where 1 MiB pieces reduced time from 18.160 to 13.244 ms. The gain shrank as network delay increased.

## Results

All columns use the [buffered TCP protocol](../README.md) with 16 trees per compute tile and 24 corrections per message. The baseline is the previous executable, rerun in this campaign. A 256 KiB tile holds 16,384 blocks and a 1 MiB tile holds 65,536. The early-send variant generates and submits the first 24 corrections before sender code refresh. All times are ms per pair.

| OTs | Measured RTT | Previous | 256 KiB | 256 KiB, early send | 1 MiB |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 524,288 | 1.055 | 3.666 | 3.314 | 3.289 | 3.433 |
| 1,048,576 | 0.046 | 7.505 | 6.190 | 6.213 | 6.227 |
| 1,048,576 | 1.055 | 7.863 | 6.569 | 6.665 | 6.545 |
| 1,048,576 | 10.280 | 10.806 | 10.673 | 10.625 | 10.656 |
| 1,048,576 | 40.523 | 26.085 | 26.162 | 25.924 | 26.177 |
| 1,048,704 | 1.055 | 7.716 | 6.655 | 6.697 | 6.629 |
| 2,097,152 | 1.055 | 18.160 | 13.558 | 13.819 | 13.244 |

**Use 256 KiB as a starting point for a short-delay implementation.** It helped at every size tested at 1 ms. At 2²⁰ the 0.024 ms advantage of 1 MiB falls within the run-to-run variation. At 2²¹ the larger tile was faster in all four passes. At 40 ms the early send saved 0.161 ms against the previous build. This small difference needs further testing on a real link.

## What changed

The [receiver](receiver.inc) can generate a prefix before its first receive. It folds each tree sum into the temporary base share, then applies that share, the peer correction and the choice bit at the puncture. The [sender](sender.inc) can independently advance a whole number of messages before setup. Both preserve the correction order and message boundaries. The [prefix helper](prefix.inc) preserves the final incomplete epoch when switching back to tiled generation. The receiver still uses the same code seed and expansion counter as its peer.

At 1 ms added RTT, generating all receiver leaves ahead raised pilot time from 7.999 to 8.802 ms. Early sender generation moved the first send from 1.005 to 0.140 ms in the 256 KiB confirmation, but pair time rose from 6.569 to 6.665 ms. An earlier first message alone is a poor predictor of completion time.

The main improvement came after reverse scatter. Each party previously wrote a 16 MiB compressed intermediate at 2²⁰ and read it for hashing. The [outer adapter](outer.cpp) visits complete groups of 128 outputs. [Sender](send_hash.inc) and [receiver](recv_hash.inc) hash the group batches immediately and reuse the beginning of the existing expansion allocation. The receiver writes choice bits at the tile's global bit offset. Final hashed outputs still use streaming stores. The [assembly experiment](prefetch.py) keeps the generated large-input read prefetches and changes the 32 non-temporal output stores to cached stores. Peak allocation is unchanged.

**Scope.** This is an isolated random OT benchmark. The adapter defers the outer stage to the hash call, so between expansion and hashing the intermediate buffer cannot be used as a complete correlated OT result. A library implementation should expose the tiled consumer only on the packed random OT path and preserve the existing in-place API for callers that need the full intermediate. The prototype assumes stationary, semi-honest, non-debug runs after initial expansion with matching peers. It changes neither wire framing nor the installed SPIN and libOTe libraries.

## Measurement and reproduction

The [receipt](../../../../../../data/turbo_ot_tiles_20261221.json) records process medians. Peach is a Ryzen 9 7950X at 4.5 GHz, boost off, GCC 15.2. A single paired benchmark ran on CPUs 15 and 7 with a TCP relay on CPU 4. Each way the relay delays bytes by half the configured RTT. This measures propagation delay over loopback. ACKs stay local, and the experiment does not model loss or bandwidth limits. Each process measured five echo RTTs. The timer includes dispatch, both hashes and the final coproto flush. Seed-cache construction, provisioning fresh base correlations and output verification are outside the timer.

Four passes rotated the four cases through each position. After five warmups per process, 31 batches were timed at 2²⁰ and 21 at each other size. Tables use medians of process medians. All 2,992 confirmation batches verified. Another 384 fixed-seed output digests matched the explicit permutation reference across four sizes, including partial tiles. The prefix and initial hash sweeps were exploratory single-process runs.

Use a fresh `leadtest/` next to the completed `network/` and `epoch/` builds from the previous experiments. Copy this folder's files there and run [run.sh](run.sh) on an idle host. The scripts derive their compile and link commands from the pinned build. Regenerate machine-specific build directories when moving hosts. [measure.sh](measure.sh) encodes the schedules. In the receipt, `prior` is the previous buffered executable. An `h` prefix denotes the small-input cached kernel and `p` denotes the prefetched variant. The next two numbers give sender and receiver hash tile sizes in blocks. Optional trailing numbers specify the sender and receiver lead in trees, capped at the partition count. A trailing `c` uses cached prefix generation.

The checksum-verified off-host archives contain the exact source snapshots, generated assembly, build commands, machine configuration, executables, scripts, raw samples and reference digests. Regenerate synthetic inputs from the benchmark seeds.
