# Paper and research

Start with the [SPIN manuscript](paper/README.md). The production library is
separate, in [`../spin/`](../spin/README.md), and does not depend on this tree.

- [`paper/`](paper/README.md): the manuscript (Turbo SPIN, with Scalable SPIN and
  the Accumulator and Random SPIN warm-ups), its data, generators and timing
  harnesses.
- [`lean/`](lean/README.md): the Lean development, including the Turbo SPIN
  certificates and the Scalable SPIN checks, with its producer scripts.
- [`artifact/`](artifact/README.md): reproduction checks and the paper-to-source map.
- [`blog/`](blog/): the blog post built from the application data.
- `workstreams/`: research inputs the current material still reads:
  - [`turbo_spin_migration`](workstreams/turbo_spin_migration/README.md): the
    shared inner and the Scalable SPIN numerical certificates;
  - `inner_design`, `k18_margin60`, `k20_small_outer_screen`, `k16_outer_routing`:
    inputs to the Lean producer scripts;
  - `paper_architecture`: the Scalable SPIN BA-outer certificate bundle;
  - `permutation_locality`: provenance of the library's packet kernels;
  - `transposed_comparison`: the external encoder-comparison campaign;
  - `otgen_kernels`: OT-generation kernel experiments.
- `constructions/`: two frozen files pinned by the Scalable certificate manifest.
- `scripts/check_repository_hygiene.py`: run by the repository-hygiene CI job.

Earlier research (BCH--IMT, riffle and field-SPIN explorations, older paper
drafts) was removed on 2026-12-01; git history keeps it.
