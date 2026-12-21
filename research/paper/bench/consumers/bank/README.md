# Why banked refresh slows the next transpose

The [integrated follow-up](../NATIVE.md) implements this policy in the generator and measures it across sizes.

**Refreshing the route changes which scratch lines get cached.** On Peach, keeping a fixed 18 MiB set of scratch destinations cached brought the stationary OT pair within 1.0% of regular OT when the parties used separate L3 caches. Streaming all scratch stores worked better when both parties used the same core. These are experimental link-time variants for Linux x86-64 at 2²⁰. The [previous frontend](../STATIONARY.md), SPIN archive and paper tables remain unchanged.

## Isolating the gap

The [previous run](../STATIONARY.md) measured sender-only transposes of 2.026 ms for regular OT and 2.687 ms for stationary OT. The size of this gap varied. In a new phase-timing run the figures were 2.033 and 2.921 ms. Reverse scatter accounted for 0.711 ms of the 0.888 ms difference and the outer kernel accounted for 0.176 ms. The stationary refresh itself took another 0.540 ms before the transpose timer started.

The [isolated replay](factors.cpp) generates the same 32 MiB input with streaming stores, optionally reading a separate 32 MiB source. It times the transpose, restores the identical input and times the same plan again. Only this diagnostic varies the seed components independently. Every stationary OT measurement includes the complete refresh and checks that the peers advance together.

| Plan | Generated input, ms | With extra source read, ms | Repeat with source read, ms |
| --- | ---: | ---: | ---: |
| Fixed full | 2.000 | 2.267 | 2.269 |
| Fixed bank | 1.999 | 2.020 | 2.022 |
| Refresh a separate bank, use the fixed one | 2.075 | 2.308 | 2.232 |
| Change inner seed only | 2.048 | 2.061 | 2.031 |
| Change route seed only | 2.404 | 2.904 | 2.638 |
| Change both seeds | 2.404 | 2.920 | 2.642 |

The route seed also controls the outer coefficients. A separate store-policy comparison holds the entire map fixed across variants. The original split kernel caches the first 22 MiB of stores in traversal order. At this size the bank permutes 64 regions of 512 KiB and rotates entries inside each. A new route added a median of 7 MiB of addresses to the cached set per transition. Changing only the inner seed added zero. The address counts describe the intended cache policy. Actual DRAM traffic can differ.

The [adapter](region_policy.cpp) follows each region back to its original bank index. The [assembly generator](generate_regions.py) switches between the existing cached and streaming loops only at region boundaries, carrying the same state throughout. At an equal budget of 44 cached regions, using bank order in place of traversal order cut the sender-only transpose from 2.854 to 2.225 ms in the policy sweep. This isolates an effect of destination reuse independent of the size of the cached set. The final tests used 36 regions or zero based on the paired sweep.

## Paired results

Times below come from the same timing probe. CPU 15 runs the sender. The receiver and verifier take their turns on CPU 15 or on CPU 7 in another L3. Pair time sums the two measured party intervals within each sample. It includes expansion, refresh, transpose and hashing. The last column adds the full peer output comparison. Setup, base correlations, affinity changes and network time are outside the intervals. These sequential runs do not measure concurrent peers.

| Placement and policy | Sender transpose, ms | Receiver transpose, ms | Pair, ms | With check, ms |
| --- | ---: | ---: | ---: | ---: |
| Separate, original | 2.649 | 3.085 | 12.046 | 13.577 |
| Separate, 36 regions | 2.225 | 2.346 | **10.965** | **12.547** |
| Separate, streamed | 2.762 | 2.747 | 11.670 | 13.204 |
| Separate, regular reference | 2.195 | 2.176 | 10.853 | 12.388 |
| Same core, original | 3.503 | 3.502 | 13.506 | 15.254 |
| Same core, 36 regions | 3.210 | 3.164 | 12.966 | 14.931 |
| Same core, streamed | 2.843 | 2.838 | **11.951** | **13.684** |
| Same core, regular reference | 2.931 | 2.859 | 11.958 | 13.701 |

The frontend without phase instrumentation measured 13.579 ms for the original pair, 13.034 ms with 36 regions and 11.838 ms streamed on one core. The reduction was 12.8%. The 36-region sender alone measured 2.189 ms for transpose against 2.040 ms for regular. With separate caches the paired sender was 0.036 ms above its own solo result. The receiver remained 0.157 ms above that sender-only reference.

## Reproduction and checks

The [receipt](../../../data/turbo_bank_20261221.json) contains process medians, the replay and policy controls, and SHA-256 hashes. The frozen static library matched the [packed and streamed frontend](../STATIONARY.md). The separate benchmark object overrides the reverse scatter for banked 2²⁰ in-place transposes. It uses GNU linker wrapping and the measured generated assembly revision. Other sizes and regular requests continue through the original function.

1. From an empty directory on Peach, run [prepare.sh](prepare.sh) with the frozen SPIN source directory, static library and generated `SpinReverseSplit.S` as arguments. This builds the adapters, runs direct comparisons and performs the seed controls. Each replay case uses three processes, eight warmups and 51 timed pairs. The intermediate kernel and policy sweeps used two processes of 51 and 31 measured batches respectively.
2. Save the unmodified stationary frontend and timing probe as `prev/frontend` and `prev/probe`. Repeat each original link with `policy.o` and `policy36.o` before the libraries and the linker argument in `wrap.flags`. Save the outputs as `front36` and `probe36`. Repeat with `policy0.o` for `front0` and `probe0`.
3. Run [paired.sh](paired.sh) on an idle 7950X at 4.5 GHz with boost off. Processes run sequentially. Three passes rotate the three stationary executables through each order position, with five warmups and 101 measured batches per process. Results are medians of process medians.

Each variant matched the original encoder in 42 full-buffer comparisons, including 32 banked calls at the target size. A separate address check confirmed that all 294,912 cached lines remained identical across those 32 plans with 36 regions selected. Both frontends matched the eight fixed-seed reference digests. All 3,333 timed paired batches verified. The off-host archive preserves the source snapshots, generated assembly, build and link records, executables, raw measurements and checksums. Recreate machine-specific build directories when moving hosts.
