# SPIN review before the ePrint update

**Final audit, 18 December 2026.** [Version 2](https://github.com/ladnir/spin_codes/commit/9457169cea454e8f51f29f1cbe34a98691d6a913) is on GitHub main. No blocking issue remains from this review. A clean build from the staged source matched all 91 pages of the author PDF in text and rendering. The table checker now passes with LF and CRLF inputs, all four table bodies are unchanged, and 16 focused tests passed. I checked all seven Turbo parameter plans and the 56 timing entries. I did not rebuild the complete Lean certificate trees, rerun the benchmarks, or replay the historical BCH checks that need missing receipts. The original findings below describe the earlier draft. The ePrint upload is pending.

Reviewed 18 December 2026 at commit `79d45b7f`. The baseline is the 84-page [12 November version of ePrint 2026/2317](https://opencryptology.org/2026/2317) and its [PDF](https://opencryptology.org/2026/2317.pdf). Page numbers below refer to the new 90-page author build. The old and new versions have the same title and authors.

**Follow-up on 18 December** — The working tree now addresses findings 1–5. A clean run of the [new generator](../lean/scripts/replay_turbo22.py) reproduced the 64.25152-bit endpoint source for exponent 14. A complete independent Lean rebuild remains outstanding. The abstract and introduction now highlight the Lean proofs for both families, including the Scalable SPIN bound of \(272N\) gates in each direction. Section 9.2 distinguishes ideal setup from the fixed benchmark seeds. The original review follows the timing check below.

## Flock timing check

Keep the reported ratios and identify the two builds. I reproduced the totals from retained trials without rerunning benchmarks. The four November CSVs match the SHA-256 digests in the [Turbo receipt](data/turbo_applications_20261117.json). The September process medians reproduce the [Ligerito totals](data/flock_integrated_20260929.json).

| Compressions | Draft ratio | September rule for both | Relative change | Pooled trials 1–8 for both |
| ---: | ---: | ---: | ---: | ---: |
| 16,384 | 2.479821× | 2.483564× | +0.151% | 2.491657× |
| 65,536 | 1.743811× | 1.745293× | +0.085% | 1.744667× |

The September rule averages the two process medians of total_ms for trials 5–8 inclusive. It gives Turbo times of 86.70281625 and 327.398052 ms. The draft Turbo times pool trials 1–9 from both processes. Use unrounded values for the ratios. At the larger workload the last displayed digit changes from 1.74 to 1.75 under the common September rule.

For reproduction, the Hypercat checkout has the September CSVs under `results/flock-spin/commit-integration-20260929/artifacts/bench-final/` at commit `265dab33`. Use the two native-fast100 runs listed in the receipt for each workload. The November pairs are `results/turbo-paper-20261117/flock-{14,16}-p{1,2}.csv` at `ec75bb42`.

As a separate check, compare September's SPIN runs with November's Turbo runs under the September rule. Zerocheck changed by +0.34% and −0.30%, lincheck by −0.49% and +0.25%, and witness generation by −1.59% and −3.78%. These comparisons use two different SPIN integrations. They cannot isolate the effect of the build changes. A paired run on a new host could measure a fresh comparison but would not recover the original build effect.

## Section 8 follow-up

The revised text describes the two passes in the measured implementation. At \(K=2^{20}\), the scratch array has \(K/128\) groups of 260 records each, including padding. At 16 bytes per record this gives 32.5 MiB. The [campaign CSV](data/turbo_s22_transpose_campaign.csv) reproduces all seven table entries. Each size uses one page policy, so the text now reports the policy without drawing a comparison between page sizes.

The separate [November 10 locality study](../lean/REVISED_SPIN_PROOF_PLAN.md#L3599) records the following sums of the route and outer medians. Each percentage is the time saved divided by the two-pass time with arithmetic. Table 2 times the entire call separately.

| K | With arithmetic (µs) | Data movement only (µs) | Reduction |
| ---: | ---: | ---: | ---: |
| \(2^{20}\) | 1,593 + 1,265 | 1,508 + 1,097 | 8.85% |
| \(2^{22}\) | 7,711 + 5,169 | 6,378 + 4,406 | 16.27% |
| \(2^{24}\) | 33,426 + 20,664 | 29,294 + 17,651 | 13.21% |

## Original review

**Recommendation — hold the upload for a focused revision.** The leading numerical results agree with the records I checked. The most important correction concerns how Appendix C proves a bound over a range of occupations. Two other passages attribute the application benchmarks to the wrong encoder. Readers also need a working way to regenerate the Lean certificates.

## What changed since the public version

| Topic | November PDF | Local manuscript |
| --- | --- | --- |
| Asymptotic result | Structured SPIN with IMT transvections | Scalable SPIN with independent uniform invertible 22-bit state updates. Same native-length 11% distance target and linear work, different random experiment and proof. |
| Finite result | Five half-rate BCH–IMT lengths and two quarter-rate bounds | Seven half-rate Turbo lengths in Theorem 3. BCH–IMT moves to Appendices D–G. |
| Transpose at \(K=2^{20}\) | BCH–IMT, 9.289 ms | Turbo, 2.854 ms. Separate campaigns with different memory policies. |
| Regular Silent OT | 89.0 million hashed OTs/s | Same BCH–IMT sender measurement at \(K=2^{18}\). |
| Standalone PCS, 512 MiB | 509 ms | Turbo, 274 ms for the square shape and 273 ms for longer rows. |
| Flock | 1.63–2.29× | 1.74–2.48× across the two workloads, with larger proofs and slower verification. |

I would add a short revision note near the introduction. Mention that the earlier zero-extension discussion for arbitrary requested lengths has been dropped. Section 6 now states the theorem only at native lengths. The archived manuscript and the current proof use different inner laws even though the headline asymptotic guarantee is unchanged.

## Corrections before upload

### 1. Restore the missing normalizations in Appendix C

**Pages 51–52, [turbo_appendix.tex](turbo_appendix.tex#L54), especially lines 92–113. CWC-07, 08, 11.**

The current explanation would give a log-concave expression. The proof needs log-convexity. For fixed power \(\alpha\), tilt \(z\), and positive marker \(t\), write \(C_q=\binom Lq\). The union over active sets contributes \(C_q\). Each of 64 independently shuffled regions contributes a factor \(C_q^{-1}\). The bound in [TailMarkerRange22](../lean/SpinCodes/Turbo/TailMarkerRange22.lean#L134) is

\[
 F(q)=C_q\left(\frac{\beta_{\rm RS16}^q}{z^H}\right)^\alpha
           (C_q t^q)^{-64} W
     = W z^{-\alpha H} C_q^{-63}
           (\beta_{\rm RS16}^{\alpha} t^{-64})^q ,
\]

where \(W\) is the sum of the entries in the initial-state row of the powered marker matrix and is independent of \(q\). Log-concavity of \(C_q\) makes \(C_q^{-63}\) log-convex. The maximum over the integer interval occurs at an endpoint. The **sum** over that interval is at most its number of integers times the larger endpoint bound. This last factor is included by the [endpoint generator](../lean/scripts/ladder_tail22.py#L266).

Explain why fractional powers enter before introducing the polynomial. For one and two active groups, bound the expected counts directly. For \(q\ge3\), fix an active set \(S\), then condition on how many slots from \(S\) each step receives. If \(A\) bounds the conditional mean number of bad messages with active set \(S\), their conditional existence probability is at most \(\min(1,A)\le A^\alpha\), for \(0<\alpha\le1\). Average over the counts, then sum over \(S\). This order keeps the active-set count outside the power. The fractional bound controls a probability and need not bound the unconditional expected count. See [BadSplit22](../lean/SpinCodes/Turbo/BadSplit22.lean), [RoutingFractionalEndpoint22](../lean/SpinCodes/Turbo/RoutingFractionalEndpoint22.lean#L15), and [RoutingFractionalTail22](../lean/SpinCodes/Turbo/RoutingFractionalTail22.lean#L15).

For a reader who wants to reconstruct the computation, identify the two-step coefficient. If \(B_a\) bounds one step with \(a\) selected slots, the term for \(a,b\) is
\(\binom{16}a\binom{16}b x^{a+b}(B_a B_b)^{\circ\alpha}\).
The power acts entrywise after matrix multiplication. A region contains \(L/32\) pairs. See [MatrixCoefficient22](../lean/SpinCodes/Turbo/MatrixCoefficient22.lean#L72).

Two smaller fixes belong in the same passage.

- The final marker has \(\alpha=1\) in all seven plans. Its value is \(11786/219\) at exponents 16, 20 and 22 and \(10829/545\) at 24. Restrict the power-of-two statement to the plans that use it, or omit it. See the [plans](../lean/ladder_plans/).
- At lines 72–75, justify \((Q-1)^{h-4}\) by fixing the \(8-h\) zero columns and choosing \(h-4\) further nonzero columns. Those four positions determine every RS row. Alternatively use the weaker \(Q^{h-4}\) bound and compare \(Q^{h-4}/(Q-1)^h\) directly with \(65535^{-8}\), as [RS8AtomEnvelope](../lean/SpinCodes/Turbo/RS8AtomEnvelope.lean#L44) does.

### 2. Make the benchmark attribution unambiguous

**Pages 22–23 and 78, [turbo_spin.tex](turbo_spin.tex#L101), [implementation_appendix.tex](implementation_appendix.tex#L118), [applications.tex](applications.tex#L4). CWC-05, 10.**

Section 7 assigns all application measurements to BCH–IMT. Appendix G.1 explicitly assigns the measured polynomial commitments to BCH–IMT. Both conflict with the abstract, Sections 8–9, Appendix H, and the [November receipt](data/turbo_applications_20261117.json). The pinned Hypercat revision d45fee64 selects PacketRs8T64 for the forward encoder.

Suggested replacement for the end of Section 7

> Table 2 reports precomputed Turbo SPIN transposed encoding times. The polynomial commitment and Flock experiments use Turbo SPIN. The Silent OT experiments use BCH–IMT.

Open Appendix G.1 with “Table 11 compares ordinary and transposed encoding for BCH–IMT.” Label Tables 10–12 with the family wherever “SPIN” alone could suggest Turbo. The 3.4× comparison with original BAA belongs to BCH–IMT. The draft correctly avoids presenting a matched Turbo speedup against BAA.

### 3. Match the Flock comparison to the timing records

**Pages 25 and 89–90, [applications.tex](applications.tex#L139) and [flock.tex](flock.tex#L54). CWC-08, 10.**

Remove “balanced” from the main text. The [September Ligerito data](data/application_results.json) use the mean of two process medians, four timed proofs per process. The [November Turbo data](data/turbo_applications_20261117.json) use the pooled median of eighteen proofs. The recorded revisions differ, and the earlier campaign refers to source snapshots. A common host and nominal compiler settings do not establish identical surrounding code. Either document which optimized kernels the two snapshots share or describe the results as ratios across campaigns. Use the latter wording in the abstract as well. A fresh paired run would be needed to isolate the effect of replacing just the PCS.

The arithmetic works out to \(215.3320/86.8337=2.4798\) and \(571.4056/327.6764=1.7438\). Keep the two workloads, proof sizes and verification costs beside the speedups.

### 4. Connect the verification claims to the correct theorems

**Pages 1, 21–22 and 52–53, [abstract.tex](abstract.tex#L14) and [turbo_appendix.tex](turbo_appendix.tex#L122). CWC-03, 08, 09.**

The abstract's rate claim has a separate formal proof. Appendix C currently says rate is outside the formal statement. Distinguish the seven probability endpoints from [turboRealizedCode22_rate](../lean/SpinCodes/Turbo/CodeRate22.lean#L47), which proves rate \(1/2\) for each positive size parameter and each setup with distinct evaluation points. [CodeProperties22](../lean/SpinCodes/Turbo/CodeProperties22.lean) connects the emitted linear map to the weight event. The Scalable entry point is [ScalableCertified](../lean/SpinCodes/UniformMixer/ScalableCertified.lean), distinct from the earlier IMT theorem.

Suggested abstract wording

> For each \(K=2^e\) with \(e\in\{14,16,18,20,22,24,26\}\), every Turbo SPIN setup gives a binary code of rate \(1/2\). Under the ideal setup distribution, the probability that its minimum distance is at most \(N/10\) is below \(2^{-52}\). We verify the rate and the seven distance bounds in Lean.

State in Section 9.2 that the experiments use fixed public seeds. The theorem concerns ideal random setup. The interactive testing calculation conditions on a good code and a fixed matrix. The 100-bit testing target excludes setup failure, extraction and Fiat–Shamir losses. Keep those qualifications in the abstract and tables.

### 5. Make certificate regeneration work from the cited repository

**Page 53, [turbo_appendix.tex](turbo_appendix.tex#L140) and the [regeneration guide](../lean/ladder_plans/README.md). CWC-04, 10.**

- The instructions assume a pre-existing output directory and an untracked coarse packet profile. With the G14 plans copied into a fresh temporary directory, the families stage failed on the missing profile. The [profile generator](../lean/scripts/prepare_turbo_coarse_candidates.py#L29) requires a physical receipt. Deriving its map fields from Appendix B's masks let me generate all 25 profiles and all 14 G14 families. Document this step with a tracked input or derive it from the checked map. For replay, load the supplied config directly. Running the config stage searches again and overwrites it.
- The [one-group generator](../lean/scripts/emit_turbo_k20_sparse_cert22.py#L218) unconditionally opens an author-specific absolute path in another checkout. Supply the exact shell data or replace this dependency with a portable independent check. The build instructions also reference an untracked host-specific build helper. Give a public build command and resource requirements.
- [LadderAudit](../lean/SpinCodes/Turbo/LadderAudit.lean) covers 14 through 20 and [G22Audit](../lean/SpinCodes/Turbo/G22Audit.lean) covers 22. Add separate G24 and G26 checks or state which audits are available and where the two remaining build results are recorded. The [work log](../lean/REVISED_SPIN_PROOF_PLAN.md#L3746) records both builds. It distinguishes build-time checking from independent replay of the handwritten modules.
- The [Lean README](../lean/README.md#L355) still calls both results open. The [paper README](README.md#L3) lists three Turbo lengths and assigns PCS to BCH–IMT. The [root README](../../README.md#L7) describes a library with both families while the [library guide](../../spin/README.md#L16) says version 0.4 removed BCH–IMT. Pin the actual revisions for the legacy measurements and refresh these entry points.

## Other edits worth making

- **Section 1.1 and Section 6.1** — Say that different *packets* within one group reach different regions. Four bits of a Turbo packet travel together. Replace “larger finite Turbo profiles” with “all seven Turbo lengths.” Use “22-bit state” and “15-bit state” throughout. The corresponding state spaces have \(2^{22}\) and \(2^{15}\) elements. CWC-03, 05.
- **Appendix C, lines 39–43** — Uniformity of the nonzero labels comes from averaging over the independent column maps. A shuffle of a realized word only permutes its labels. Specify the averaging before conditioning on \(v\). CWC-08.
- **Section 8, lines 46–53** — The last region determines when a full group is available. It does not prove that every partial computation must wait or that any fusion changes the code. Restrict this observation to the measured implementation. Give the skeleton times and denominator behind the 9–16% comparison, or drop the implied performance ceiling. CWC-09, 10.
- **Section 9.2, page 24** — The line with “Fast100/Slim100” extends 32.64 pt past the text block. Split the sentence, for example “Appendix H.2 describes allocation and serialization for each implementation. It also gives the Fast100 and Slim100 parameters.” The other three overfull lines are about 1–5 pt. CWC-06.

## Checks performed and limits

| Check | Result |
| --- | --- |
| Author build and visual review | 90 pages, 27 bibliography entries, no unresolved citations or cross-references. Reviewed the page overview and inspected the main overflow and marker discussion at reading size. |
| Scalable numerical checks | The production map matches all 22 masks and 64 feedback columns. All 16 packet slots have rank four. Enumerating the image gave the stated spectrum. The first nonzero dual weight is eight. At both 256 and 512 bits the dense checker accepted 46,317 boxes with largest upper exponent about \(-1.00147141165\cdot10^{-7}\). The sparse checks and 62 fixed-occupation endpoints also passed. |
| Turbo plans | All seven \(L,K,H\) triples and \(H+1\) values agree. The occupation intervals partition \(3,\ldots,L\) without gaps. The exact cutoffs are 40, 50, 95, 190, 545, 123 and 127. Table 1 rounds down from the recorded Lean bounds. The packet counts sum to \(2^{128}-1\). |
| Turbo transpose | Recomputed all seven Table 2 medians from [56 process medians](data/turbo_s22_transpose_campaign.csv). The largest relative deviation was 0.966%. At \(K=2^{20}\) the median was 2.8543335 ms or 1.361 ns per input record. |
| Application tables | The exact checker passed in an isolated copy using LF for the Turbo JSON and the original Windows bytes for older receipts. The normal Windows checkout fails on a hash comment. An all-LF copy fails the older Flock hash. Standardize which bytes each digest covers and refresh the pins. The measured proof-size reduction is 31.66%. |
| Conditional calculations | The checker gives about 100.042 and 100.024 bits at 2,045 samples and 102.221 bits for the sum of two Flock bounds at 2,110 samples each. These numbers apply to the stated interactive fixed-matrix calculation. |
| Other tests | 16 outer-tail, finite-probability and Bolt tests passed, as did the shared-inner transfer test. The current finite BCH integration check could not load FULL_M16_VERIFIED.json. The historical IMT integration check also lacks ASSEMBLY_FINAL.json and concerns the superseded asymptotic proof. |

I did not regenerate and recompile the seven complete Lean certificate trees, independently reprove the paper, or rerun performance benchmarks. The measurements above come from the retained records. The review leaves the manuscript and archive untouched.

**Recommended next pass** — Correct Appendix C and the application labels first. Then make one end-to-end certificate replay work in a fresh checkout and pin the artifact. Decide whether to retain the explicitly labeled historical BCH–IMT measurements or complete the separate [Turbo-only experiment plan](BENCHMARK_RERUN_PLAN.md) before changing the OT claims.
