# Reproducing the paper

Run commands from `research/` unless stated otherwise. Nothing here runs a
benchmark implicitly. Never run two benchmarks at the same time.

## 1. Quick checks

```sh
python -B artifact/reproduce.py quick
python -B -m unittest discover -s artifact -p "test_*.py"
python -B -m unittest discover -s paper -p "test_*.py"
```

`quick` authenticates the 31 pinned inputs of the Scalable SPIN BA-outer
certificate and checks the generated PCS and Flock tables against their data.
It is not a numerical replay.

## 2. Build the paper

`python -B artifact/reproduce.py paper` runs the quick checks, then builds the
author version under `research/output/pdf/`. [The paper guide](../paper/README.md)
gives the direct `latexmk` commands for both versions.

## Current Scalable SPIN theorem

The current 11% theorem uses the shared Golay--BAA outer, one-bit regional
route, and the 64-bit, 22-state uniform-mixer inner. Its numerical inputs and
scripts are tracked. From `research/`, with Python assertions enabled and
`python-flint`, NumPy, and SciPy installed, run:

```sh
python -B workstreams/turbo_spin_migration/verify_pair_return_map.py --spectrum
python -B -m unittest workstreams.turbo_spin_migration.test_shared_inner_transfer
python -B workstreams/turbo_spin_migration/shared_inner_dense_certificate.py --max-boxes 150000 --precision 256
python -B workstreams/turbo_spin_migration/shared_inner_remaining_certificate.py --precision 256
```

The map check compares the manuscript's 22 masks with the production map,
enumerates its expansion spectrum, and checks its feedback columns. The exact
toy test checks the orientation of the
three-state envelope. The dense checker uses floating-point optimization to
propose witnesses, then accepts boxes only after rational-witness,
outward-rounded Arb checks; it covers the positive-occupation domain. The
remaining checker proves the sparse Collatz and outer-endpoint inequalities,
the one- and two-row bounds, and the 62 fixed-row endpoint inequalities.
The dense command should report `proved_dense_exponent` with 46,317
accepted boxes; the remaining command should report
`outward_local_inequalities`. Its `full_asymptotic_theorem: false` field
marks the boundary between these numerical gates and the analytic proof.
Repeat the last two commands with `--precision 512` for a higher-precision
cross-check. Neither numerical checker proves the full theorem by itself:
the outer-selection and routing lemmas, full-state regional comparison, and
first-moment assembly are analytic arguments in
[the proof](../paper/structured_proof.tex) and
[appendix](../paper/structured_uniform_appendix.tex).

The outer-spectrum inputs are the tracked `OUTER_REFINED.json` and the
separately verified 31-support majorant in
`workstreams/paper_architecture/certificates/single_sampled_ba_rm2sub/`.
The supporting outer-tail checks are listed in
[PAPER_MAP.md](PAPER_MAP.md#shared-outer-tail-replay). The 31 supports are
not a subset of the 39 supports used by the dense checker.

## Turbo SPIN certificates

The Turbo SPIN distance certificates at K = 2^14, 2^16, ..., 2^26 are Lean
developments under [`lean/`](../lean/README.md); the paper's Turbo appendix
maps each statement to its module. A module counts as checked only when its
build exits 0 and its axioms are limited to `propext`, `Classical.choice` and
`Quot.sound`.

## Encoder correctness and performance

The production library and its tests are in [`spin/`](../../spin/README.md). Its
tests compare every kernel with a scalar reference and check bitwise
forward/transpose adjoints. The paper's timing harnesses are under
`paper/bench/`, with provenance in
[the timing ledger](../paper/REGULAR_OT_PERFORMANCE.md):

- `run.sh` and `turbo_transpose_bench.cpp`: the Turbo transposed table.
- `cmp.sh` and `cmp_bench.cpp`: ordinary encoding, setup and memory, and the
  Turbo row of the encoder comparison.
- `paperot.sh`: the libOTe Silent OT campaign.

Each script runs serially, pinned to one core, under shared benchmark locks.
