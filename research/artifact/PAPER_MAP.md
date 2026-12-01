# Paper-to-code map

Author-side research map, not the scope of the distributed artifact.
The [core-code guide](README.md) defines the artifact; numerical evidence and
comparison experiments are outside that scope.

LaTeX labels identify results across renumbering. GitHub is authoritative;
older notes may contain historical worktree paths. Unless a section changes
directories explicitly, run its commands from `research/` (`cd research` from
the repository root).

## Manuscript layout

The main paper keeps the construction, central proof, finite guarantees,
transposed-encoder comparison, and standalone PCS comparison.
The main [Applications section](../paper/applications.tex) summarizes
PCG, PCS, and Flock results; detailed Flock and Bolt tables are supplementary.

- [Scalable proof](../paper/structured_proof.tex): main argument;
  [its appendix](../paper/structured_uniform_appendix.tex) gives the
  uniform-mixer estimates. The outer-selection proof remains in
  [structured_appendix.tex](../paper/structured_appendix.tex).
- [Implementation appendix](../paper/implementation_appendix.tex): Turbo SPIN
  implementation, setup cost and memory, ordinary-vs-transposed timings, and the
  same-host comparison with BAA, Expand--Convolute and RAA.
- BCH--IMT (finite certificates, engineering curves, its encoder and tables) was
  removed from the paper in version 2, together with its generators, checks and
  evidence; git history keeps them.
- [Application appendix](../paper/applications_appendix.tex): measured Silent
  OT timings, full PCS and Flock methods, and labeled comparison projections.
  [The Silent OT ledger](../paper/REGULAR_OT_PERFORMANCE.md) pins the libOTe
  measurements and their reproduction contract.

All are included in both PDF builds. Figure/table generators and data
bindings are unchanged; moving a result does not change its evidence scope.

## Result-to-code index

| Paper result | Current sources | Check or reproduction |
|---|---|---|
| Common first-moment framework | [framework.tex](../paper/framework.tex) | Analytic argument. |
| Accumulator and Random SPIN | [accumulator_spin.tex](../paper/accumulator_spin.tex), [random_spin.tex](../paper/random_spin.tex), [proof_appendix.tex](../paper/proof_appendix.tex) | Analytic proofs. |
| Scalable SPIN, uniform-mixer inner at 11% (`thm:structured-spin-scalable`) | [Main proof](../paper/structured_proof.tex), [complete inner appendix](../paper/structured_uniform_appendix.tex), [research derivation](../workstreams/turbo_spin_migration/SHARED_INNER_PROOF_DRAFT.md) | The map, three-state envelope, positive-occupation cover, and sparse/fixed-occupation numerical gates have separate replay commands in [REPRODUCING.md](REPRODUCING.md). The analytic region comparison and first-moment assembly are in the paper; this is not a Lean theorem. |
| Shared BA outer tails (`lem:structured-ba-tails`) | [Appendix proof](../paper/structured_appendix.tex), [original outer certificate](../workstreams/paper_architecture/certificates/single_sampled_ba_rm2sub/linear_time_audit/LINEAR_OUTER_CERTIFICATE.md) | See the outer-tail replay commands below; exact finite regression checks are supplementary. |
| Finite Turbo SPIN at K=2^16, 2^18, 2^20 (`thm:turbo-spin`) | [Finite proof appendix](../paper/turbo_appendix.tex), [RS8 profile and proof records](../../spin/RS8.md) | The profile links each size's certificate record and the map/API checks. Those checks are distinct from the Scalable numerical replay and do not regenerate the complete finite search. |
| External comparison (`tab:transposed-comparison`) | [external campaign](../workstreams/transposed_comparison/README.md), [Turbo row data](../paper/data/turbo_spin044_encoder_comparison_20261201.csv) and [provenance](../paper/REGULAR_OT_PERFORMANCE.md) | The non-SPIN rows are the retained external campaign; the Turbo SPIN row (SPIN 0.4.4, native in-place call, same protocol) is recorded in the provenance note. |

## Shared outer-tail replay

The appendix now contains the full sparse/dense tail argument, rather than
referring back to the main body's assertion. In particular, the upper-tail
reduction costs a factor of the constituent length `b`; the sparse sum is
`O(b^(-3/2))`, so this factor still leaves a vanishing bound. Dense upper
tails use reflection of the limiting accumulator exponent, with the finite
parity shifts handled by continuity. This does not assert symmetry of a
realized constituent's spectrum.

From `research/`, run the exact finite regression checks:

```text
python -B -m unittest discover -s paper -p test_ba_outer_tails.py
```

For the two numerical proof obligations, use Python with `mpmath` installed:

```text
cd workstreams/paper_architecture/certificates/single_sampled_ba_rm2sub/linear_time_audit
python -B verify_outer_sparse_constants.py
python -B verify_outer_interval.py --mode low-tail --max-boxes 100000 --max-depth 100 --progress-every 2000
```

The 2026-09-17 replay passed both checks at 60-digit interval precision.
It reproduced the sparse geometric base upper endpoint `0.6565638131135586`
and the dense upper endpoint `-7.686951035770771e-08`, with 6,747 processed
boxes and no unresolved boxes. These checks concern the BA outer only.
The historical directory name does not change that scope.

## Application measurements

The ordinary-encoding, standalone PCS, and Flock tables are mapped in
[APPLICATION_RESULTS.md](APPLICATION_RESULTS.md). Their compact source data are
in `paper/data/application_results.json`; run
`python -B paper/build_application_tables.py --check` to check the tables.

The asterisked Bolt-max row in `tab:spin-pcs-standalone` is an amortized-limit
projection, not a complete measured prover. [BOLT_PCS_ESTIMATE.md](BOLT_PCS_ESTIMATE.md)
records its timing and communication assumptions. The arithmetic-only
[communication calculator](../paper/bolt_communication.py) supplies the proof-size
estimate; `python -B -m unittest discover -s paper -p 'test_bolt_communication.py'`
checks the Merkle expectation against exhaustive small-tree enumeration.
