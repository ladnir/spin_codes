# Pipelining the GF256 inner scan on Peach

For 2^20 inputs the large win is to issue three groups of four routed vectors immediately, then the last group after ten arithmetic instructions. The simplest loop (tune 7) gets nearly all the speedup. Tune 16 also carries four **128-bit lanes** from the previous epoch and has the best measured large-plane times. The ten-vector schedule (tune 34) is only interesting for smaller cached scratch.

All variants keep the p3 prefix, mixAsm, full scratch layout, arithmetic and encoding map fixed. The controls are the [previous pressure experiment](../pressure/README.md). These are research kernels. No production selection or distance argument changed.

## Paired measurements

Peach Ryzen 9 7950X, CPU 2, 4.5 GHz nominal, boost disabled, GCC 15.2. One benchmark at a time. We tuned on seed 113, then confirmed on 271 and 577. These seeds were already known to the project. Each cell is the median of pass medians in ms. Standalone uses six reordered passes of 43 timed calls each. The 32-plane sweep uses four passes of five sweeps. Each pass and variant starts with three warmups.

| Workload | s17 low pressure | s19 prior choice | 7 grouped | 16 pipelined |
|---|---:|---:|---:|---:|
| Standalone 271 | 3.5450 | 3.5430 | 3.4332 | **3.4277** |
| Standalone 577 | 3.5144 | 3.5063 | 3.4088 | **3.3980** |
| 32 planes 271 | 115.694 | 115.614 | 112.414 | **111.922** |
| 32 planes 577 | 115.548 | 115.253 | 112.134 | **111.921** |

On 271 the unpipelined grouped loop accounts for 95% of the reduction from s19 to 16, and on 577 it accounts for 90%. Tune 2 is the closer control with the same peeled final epoch as 16, but zero lookahead. It measured 3.4298 and 3.4075 ms. The isolated benefit of crossing the boundary was **2.1 and 9.5 microseconds**. Pass times overlap. Treat 7, 2 and 16 as close. The repeated s17 wrapper measured 3.5463 and 3.5123 ms.

The best large kernel takes 14.63 / 14.50 measured cycles per input. At nominal frequency 3 ms requires 12.875. The remaining time reduction is 12.5% / 11.7%. Arithmetic throughput alone does not explain that gap.

## Register and latency model

[epoch.py](epoch.py) rewrites the linked-order s17 instruction stream. It tracks each route address producer through the four scalar registers and renames consumers directly. ZMM22–30 are free. The ten-vector case also uses ZMM16 between its last output use and its first overwrite next epoch. The first vector is consumed early enough for that reuse. A region starts with a prologue, runs all but the last epoch in steady state, then drains the final epoch without reading a successor. Even a one-epoch region takes only the prologue and drain. State continues across regions. No register copy or extra branch was added to the steady body.

[balance.py](balance.py) redistributes all 64 address/data pairs. [front.py](front.py) groups four address loads followed by four lane loads of the same index. Each group of four ZMMs takes four such waves. It also varies prefetch placement independently. [tune.py](tune.py) selects the final matrix. All IDs below refer to **tune**. Earlier suites have independent maps.

* Tune 7 loads 12 ZMMs in three consecutive groups, executes ten arithmetic instructions and loads the last four. This uses distinct names for all 16 vectors with no inter-epoch carry.
* Tune 16 relocates the first wave. Four scalar addresses are read 96 original body instructions before the end of the arithmetic, then four low lanes are loaded with 48 arithmetic instructions left. The other lanes are inserted in the next iteration. The 16 prefetch hints stay at the top of the loop. Tune 13 moves only the addresses.
* Tune 28 and 32 both carry eight complete vectors just before the back edge. In 28 the corresponding prefetch burst moves ahead of them. In 32 it remains at the next loop head. These hints target sequential lines of the following region. They do not directly name the routed loads.
* Tune 34 spreads the ten-vector lookahead through the final 105 available instruction positions of the original schedule. It retains the original burst placement.

[model.py](model.py) audits the linked steady loop, treating XMM/YMM/ZMM writes as aliases and solving liveness across the back edge. No rsp/rbp references were found in the checked scan bodies. The gap measures instruction positions from the last lane insert to first arithmetic use, median of the first quartet. It is a proxy for scheduling freedom, not measured latency. The moving window counts load instructions excluding prefetch. The choice of 128 is a comparison scale.

| Schedule | Peak / mean live ZMM | Live at edge incl. state | Gap | Max loads in 128 instructions |
|---|---:|---:|---:|---:|
| s17 | 22 / 13.48 | 5 | 6 | 106 |
| s19 | 31 / 22.48 | 14 | 6 | 100 |
| 7 | 26 / 14.72 | 5 | 67 | 119 |
| 16 | 26 / 15.64 | 9 | 67 | 119 |
| 28 | 26 / 14.85 | 13 | 73 | 113 |
| 32 | 26 / 15.20 | 13 | 89 | 98 |
| 34 | 22 / 16.61 | 15 | 165.5 | 78 |

Per 64 outputs the steady loops all have 365 instructions, 263 vector destinations, 54 GF operations, 113 logic operations and 72 shuffles/inserts. The s17 family has 182 loads (2672 operand bytes), 16 hints and 1024 store bytes. The previous optimistic issue model gives max(54,72,239/2,2672/64,1024/32,214/3,364/6) = 119.5 cycles. The new time is about 212 cycles per epoch. More lead distance has diminishing value once the hardware can overlap the loads.

## Hardware counters

Phase 2 of the 2^20 seed 271 confirmation, normalized per input. Stall columns count overlapping dispatch token stall cycles. Demand counts near DRAM or MMIO fills (0x43 mask 0x08). Each group was counted in separate nonmultiplexed per-thread user runs. Group 4 used three passes of 27 calls, groups 3, 6 and 7 three passes of 15. Raw event definitions are in tune/events.txt and [counters.h](../counters.h).

| Schedule | Inner cycles | FP register | FP scheduler | Load queue | Demand fills |
|---|---:|---:|---:|---:|---:|
| s17 | 7.120 | 2.032 | 0.899 | 1.904 | 0.00248 |
| s19 | 7.106 | 2.350 | 1.189 | 1.253 | 0.00246 |
| 2 | 6.634 | 1.521 | 0.543 | 2.176 | 0.00243 |
| 7 | 6.654 | 1.530 | 0.538 | 2.172 | 0.00244 |
| 16 | **6.612** | 1.598 | 0.502 | 2.173 | 0.00249 |
| 28 | 6.666 | 1.558 | 0.525 | 2.195 | 0.00242 |
| 32 | 21.578 | 10.132 | 1.528 | 7.939 | 0.25681 |
| 34 | 18.364 | 14.297 | 1.002 | 0.868 | 0.13088 |

From s19 to 16 the inner saves 15.8 cycles per epoch. Against the matched peeled control 2, lookahead alone saves 0.71 cycles on 271 and 1.15 on 577. This measures net time saved, including scheduling effects. It cannot separate load latency from other execution costs. Load queue stalls increase while FP stalls fall. Adding those counters would double-count blocked cycles.

Moving the prefetch burst in the eight-vector pair brings demand fills back down by about two orders of magnitude. Moving only hints too early can also hurt. With zero lookahead on 113, placing the hints at the back edge took 3.410 ms (20), versus 4.672 ms when spread apart from demand by 64 arithmetic instructions (23). The counters show strong timing sensitivity. They do not establish the precise reason a hint failed to cover demand.

## Smaller cached scratch

Fresh planes span 512 MiB input and 1 GiB output, reusing scratch. Final output always streams. The smaller workloads use cached scratch stores and tile 4. Allocation, setup, input generation, checks and PCS hashing are outside the timer. After seeing lower cached inner cycles for 34 we ran a separate four-pass confirmation including it. Compare within rows because the absolute times drift across runs.

| Fresh sweep | s19 | 7 | 16 | 34 |
|---|---:|---:|---:|---:|
| 256 × 2^17, 271 | 101.250 | 101.144 | 101.019 | 100.407 |
| 256 × 2^17, 577 | 100.584 | 99.862 | 100.032 | 99.951 |
| 128 × 2^18, 271 | 100.050 | 99.988 | 99.779 | 99.601 |
| 128 × 2^18, 577 | 100.143 | 100.253 | 100.077 | 99.359 |

The ten-vector schedule saves 0.45–0.84 ms relative to s19 here. This is small against run-to-run variation. It is unsuitable as a universal default.

## Reproduction and next step

Run [repeat.sh](repeat.sh) from the repository root on an idle Peach host with GCC 15, user PMU access and the pinned Git object. It assembles the separately executed commands into one serial driver. The combined driver was syntax checked only. The archived phase-specific snapshots record exactly what ran. Orders in .in files use base 36, with decimal IDs in map.inc and results. [report.py](report.py) cross-checks hashes across builds. There were 511 guarded dense comparisons including controls, 49,489 timing rows including phase records and 19 input digest groups. No mismatch was observed.

The next experiment should hold tune 7 fixed and target the outer stage. It now consumes about 7.8 cycles/input versus 6.6 for the inner at 2^20, and 8.7–8.9 versus 5.2–5.4 on the smaller cached inputs. Isolate the cost of writing scratch and then reading it through the route before spending more effort on scan lookahead.

The off-host evidence record is at `C:/Users/peter/.codex/artifacts/permute_conv/epoch37-peach-QAbrwiYS/peach.tar.gz` with restore instructions alongside it. SHA-256 `b2e46dae074b9b29c96324943465f8ecd8e2eb2a81f89060dec227368ce61190`. All 433 entries and 99 pinned source hashes were verified before removing Peach scratch.
